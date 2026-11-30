"""The row map of one capture and barcode set (rules qc_row_map and
qc_row_map_empties): rows.pileup.tsv.gz.

One row per native row of each engine's site file: cellsnp-lite's
cellSNP.base.vcf.gz (cellsnp_row), the souporcell engine's variants.vcf, whose
rows are vartrix's matrix rows (vartrix_row), and popscle's pileup.var.gz
(popscle_snp_id). Each row says which panel record it is where that can be
known (panel_record_idx), how many panel records it could be
(n_candidate_parents) and how sure that is (mapping_status), from a walk of
the engine's rows against the panel in order (docs/qc_tables.md, "The row
map"):

  1. A row's candidates are the panel records equal to it on what its file
     carries: CHROM, POS, REF and ALT (upper case) for cellsnp-lite's and
     popscle's files, which hold sites only; the whole record line for
     variants.vcf, which the covered-variant scan copies from the panel with
     every sample column.
  2. Reading the rows in file order, the walk keeps, for each contig, the
     furthest panel record it has reached, and moves to a row's candidate only
     forward on that contig. A file may list its contigs in another order than
     the panel's: popscle's merged file lists chr1 to chr22 in number order.

  not_in_panel              no candidate.
  unique                    one candidate, past the furthest record reached on
                            its contig.
  one_of_identical_alleles  two or more candidates and one of them past the
                            furthest record reached, or the row repeats the
                            row above it, itself one_of_identical_alleles.
  repeated_emission         one candidate, the row repeats the row above it,
                            and that row is unique or repeated_emission.
  out_of_order              candidates, none past the furthest record reached,
                            and the row repeats no row as above.

panel_record_idx is filled for unique and repeated_emission rows only. A sum
by panel record, and a join of two engines, take unique rows only, so each
record's matrix row counts once; every other row is counted beside the result.

The walk is vectorised: candidates by sorted key, the furthest record reached
as a running maximum, and the picks of rows with several candidates found by a
fixed-point pass (a loop over those rows alone is the fallback when the pass
does not settle). No step loops over records in Python.

Outside Snakemake: no command line; main() takes the arguments the rule passes.
"""

import json
import resource
import time

import numpy as np
import pandas as pd

import qc_io

STATUSES = ["unique", "repeated_emission", "one_of_identical_alleles", "not_in_panel",
            "out_of_order"]
UNIQUE, REPEATED, IDENTICAL, NOT_IN_PANEL, OUT_OF_ORDER = range(5)
FILE_ROW = {"cellsnp": "cellsnp_row", "popscle": "popscle_snp_id", "souporcell": "vartrix_row"}
ALLELES = ["chrom", "pos", "ref", "alt"]
COLUMNS = ["capture_id", "pileup_engine", "cellsnp_row", "vartrix_row", "popscle_snp_id",
           "chrom", "pos", "ref", "alt", "panel_record_idx", "n_candidate_parents",
           "mapping_status", "panel_records_sha256"]


def _group_codes(columns):
    """One int64 code per row for the tuple of integer `columns` (arrays of
    equal length): equal tuples get equal codes. A lexsort and a pass over
    the sorted rows, all in numpy."""
    n = len(columns[0])
    if n == 0:
        return np.zeros(0, np.int64)
    order = np.lexsort(columns[::-1])
    change = np.zeros(n, bool)
    change[0] = True
    for col in columns:
        s = col[order]
        change[1:] |= s[1:] != s[:-1]
    codes = np.empty(n, np.int64)
    codes[order] = np.cumsum(change) - 1
    return codes


def _category_codes(panel_col, rows_col):
    """The codes of two categorical columns on the union of their words, so
    one word has one code on both sides; no string is touched per row."""
    a = pd.Categorical(panel_col)
    b = pd.Categorical(rows_col)
    words = a.categories.union(b.categories)
    return (words.get_indexer(a.categories)[a.codes].astype(np.int64),
            words.get_indexer(b.categories)[b.codes].astype(np.int64))


def key_codes(panel, rows, extra=None):
    """(codes of the panel records, codes of the engine rows) on the four
    allele columns, plus `extra` (a pair of arrays, one per side) when given.
    Equal keys get equal codes on both sides."""
    n = len(panel)
    cols = []
    for c in ALLELES:
        if c == "pos":
            cols.append(np.concatenate([np.asarray(panel[c], np.int64),
                                        np.asarray(rows[c], np.int64)]))
        else:
            cols.append(np.concatenate(_category_codes(panel[c], rows[c])))
    if extra is not None:
        cols.append(np.concatenate(extra).view(np.int64))
    code = _group_codes(cols)
    return code[:n], code[n:]


def contig_codes(panel, rows):
    """The contig of each engine row, as a code shared with the panel."""
    return _category_codes(panel["chrom"], rows["chrom"])[1]


def _before(v, groups=None):
    """The largest value of v before each position among the positions of the
    same group (0 before a group's first position); groups=None is one group.
    A stable sort by group, a running maximum lifted by a step per group, and
    the order put back."""
    m = len(v)
    out = np.zeros(m, np.int64)
    if m < 2:
        return out
    if groups is None:
        out[1:] = np.maximum.accumulate(v)[:-1]
        return out
    order = np.argsort(groups, kind="stable")
    g = groups[order]
    start = np.ones(m, bool)
    start[1:] = g[1:] != g[:-1]
    seg = np.cumsum(start) - 1
    step = np.int64(v.max(initial=0)) + 1
    cm = np.maximum.accumulate(v[order].astype(np.int64) + seg * step)
    prev = np.zeros(m, np.int64)
    prev[1:] = cm[:-1]
    b = prev - seg * step
    b[start] = 0
    out[order] = b
    return out


def walk(panel_keys, row_keys, max_rounds=64, row_groups=None):
    """The walk of an engine's rows against the panel, in order, one walk per
    contig.

    panel_keys: one code per panel record, in panel order (record i is
    panel_record_idx i + 1); row_keys: one code per engine row, in file order,
    on the same codes; row_groups: each row's contig code (None: one contig).
    The furthest record reached is kept per contig, so a file may list its
    contigs in another order than the panel's. Returns (mapping status codes,
    panel_record_idx with 0 where it is empty, n_candidate_parents)."""
    n, m = len(panel_keys), len(row_keys)
    order = np.lexsort((np.arange(n), panel_keys))
    skeys = panel_keys[order].astype(np.int64)
    sidx = order.astype(np.int64) + 1
    start = np.searchsorted(skeys, row_keys, "left")
    end = np.searchsorted(skeys, row_keys, "right")
    n_cand = (end - start).astype(np.int64)
    has, single, multi = n_cand > 0, n_cand == 1, n_cand > 1
    first = np.zeros(m, np.int64)
    first[has] = sidx[start[has]]
    # A record's position in the walk is its panel_record_idx. v holds what
    # each row moves the walk to: its candidate for a one-candidate row (a row
    # going backwards leaves the running maximum as it is), the first
    # candidate past the position before it for a row with several, 0 for none.
    v = np.where(single, first, 0)
    rows_multi = np.flatnonzero(multi)
    big = np.int64(n + 1)
    ckey = skeys * big + sidx
    mkey = row_keys[rows_multi].astype(np.int64) * big
    mend = end[rows_multi]

    def picks(before):
        pos = np.searchsorted(ckey, mkey + before[rows_multi], "right")
        return np.where(pos < mend, sidx[np.minimum(pos, max(n - 1, 0))], 0)

    settled = False
    for _ in range(max_rounds):
        p = picks(_before(v, row_groups))
        if np.array_equal(p, v[rows_multi]):
            settled = True
            break
        v[rows_multi] = p
    if not settled:
        # Exact, one row with several candidates at a time.
        single_before = _before(np.where(single, first, 0), row_groups)
        best = {}
        for i, r in enumerate(rows_multi):
            g = 0 if row_groups is None else int(row_groups[r])
            at = max(int(single_before[r]), best.get(g, 0))
            pos = int(np.searchsorted(ckey, mkey[i] + at, "right"))
            v[r] = sidx[pos] if pos < mend[i] else 0
            best[g] = max(best.get(g, 0), int(v[r]))
    before = _before(v, row_groups)
    forward = (single & (first > before)) | (multi & (v > 0))
    status = np.full(m, OUT_OF_ORDER, np.int8)
    status[~has] = NOT_IN_PANEL
    status[forward & single] = UNIQUE
    status[forward & multi] = IDENTICAL
    # Runs of equal rows: a row repeats the row above when their keys are equal.
    same = np.zeros(m, bool)
    same[1:] = row_keys[1:] == row_keys[:-1]
    run_first = np.maximum.accumulate(np.where(same, 0, np.arange(m))) if m else same
    first_status = status[run_first] if m else status
    repeat = has & ~forward & same
    status[repeat & single & (first_status == UNIQUE)] = REPEATED
    status[repeat & multi & (first_status == IDENTICAL)] = IDENTICAL
    idx = np.where((status == UNIQUE) | (status == REPEATED), first, 0)
    return status, idx, n_cand


def read_panel(path):
    """The panel records of rule qc_panel_records' table: the four allele
    columns (REF and ALT upper case), in panel_record_idx order."""
    t = pd.read_csv(path, sep="\t", usecols=["panel_record_idx"] + ALLELES,
                    dtype={"panel_record_idx": "int64", "chrom": "category", "pos": "int64",
                           "ref": "category", "alt": "category"},
                    keep_default_na=False, na_filter=False)
    if not np.array_equal(t["panel_record_idx"].to_numpy(), np.arange(1, len(t) + 1)):
        raise ValueError(path + ": panel_record_idx is not 1, 2, ... in order")
    return t


def engine_rows(engine, path):
    """An engine's site file as a frame: its file row (1-based for cellsnp-lite
    and vartrix, popscle's own SNP_ID), the four allele columns."""
    if engine == "popscle":
        rows = qc_io.read_popscle_var(path)
        return rows.rename(columns={"popscle_snp_id": "file_row"})
    rows = qc_io.read_vcf_sites(path)
    rows.insert(0, "file_row", np.arange(1, len(rows) + 1, dtype=np.int64))
    return rows


def map_engine(capture_id, engine, rows, panel, sha, panel_lines=None, row_lines=None):
    """The row map's rows of one engine. With panel_lines and row_lines (one
    hash per record line), rows are matched on whole records."""
    extra = None if panel_lines is None else (panel_lines, row_lines)
    pk, rk = key_codes(panel, rows, extra)
    status, idx, n_cand = walk(pk, rk, row_groups=contig_codes(panel, rows))
    n = len(rows)
    out = {"capture_id": [capture_id] * n, "pileup_engine": [engine] * n}
    for e, col in FILE_ROW.items():
        out[col] = (rows["file_row"].to_numpy() if e == engine
                    else pd.array([pd.NA] * n, dtype="Int64"))
    for c in ALLELES:
        out[c] = rows[c].to_numpy()
    resolved = pd.array(idx, dtype="Int64")
    resolved[idx == 0] = pd.NA
    out["panel_record_idx"] = resolved
    out["n_candidate_parents"] = n_cand
    out["mapping_status"] = pd.Categorical.from_codes(status, categories=STATUSES)
    out["panel_records_sha256"] = [sha] * n
    return pd.DataFrame(out)[COLUMNS]


def main(capture_id, inputs, output, log):
    """inputs: panel_records and panel (rule qc_panel_records' table and JSON),
    an engine's site file under its name (cellsnp, popscle, souporcell), and
    the site VCF (vcf) when souporcell is among them."""
    t0 = time.time()
    with open(inputs["panel"]) as fh:
        sha = json.load(fh)["panel_records_sha256"]
    panel = read_panel(inputs["panel_records"])
    parts = []
    for engine in ("cellsnp", "popscle", "souporcell"):
        if engine not in inputs:
            continue
        rows = engine_rows(engine, inputs[engine])
        lines = None
        if engine == "souporcell":
            panel_lines = qc_io.vcf_line_hashes(inputs["vcf"])
            if len(panel_lines) != len(panel):
                raise ValueError(f"{inputs['vcf']}: {len(panel_lines)} records, the panel "
                                 f"table has {len(panel)}: the two do not read one VCF")
            lines = (panel_lines, qc_io.vcf_line_hashes(inputs[engine]))
            if len(lines[1]) != len(rows):
                raise ValueError(inputs[engine] + ": record lines and records differ in number")
        part = map_engine(capture_id, engine, rows, panel, sha, *(lines or (None, None)))
        counts = part["mapping_status"].value_counts().reindex(STATUSES, fill_value=0)
        print(engine, len(part), "rows:", ", ".join(f"{s} {n}" for s, n in counts.items()),
              f"({round(time.time() - t0, 1)} s)", file=log, flush=True)
        parts.append(part)
    table = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
        {c: pd.Series([], dtype=object) for c in COLUMNS})
    qc_io.write_table(table, output)
    print("wrote " + str(len(table)) + " rows; wall " + str(round(time.time() - t0, 1))
          + " s, CPU " + str(round(time.process_time(), 1)) + " s, peak "
          + str(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) + " KiB", file=log, flush=True)


if "snakemake" in globals():
    snakemake = snakemake  # noqa: F821  (injected by Snakemake)
    with open(snakemake.log[0], "w") as _log:
        main(snakemake.wildcards.capture_id,
             {k: snakemake.input[k] for k, _ in snakemake.input.items()},
             snakemake.output[0], _log)
