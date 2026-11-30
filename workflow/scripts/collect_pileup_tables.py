"""Tables of what each pileup engine stored for one capture, read from its kept files.

Rule collect_pileup_tables (rules/qc.smk) runs this once per capture. For each
barcode set that ran (cells, and empties when barcode_sets has it) and each engine
that ran for the capture, it reads every matrix once, in chunks, and writes:

  matrices.pileup.tsv  one row per engine file: the file against its own size line,
                       against the engine's site and barcode files, its bad entries,
                       its coverage, and the checks between sibling files
  cells.pileup.tsv.gz  one row per barcode of each matrix engine's barcode file: the
                       sites it has an entry at, with REF, with ALT, with both, with
                       either and with other bases only, and its molecules by allele

The tables of the cells set go in <outs.qc>/<platform>/<capture_id>/ and those of
the empties set in its empties/ subfolder, with the same names. Every column is
defined in workflow/schemas/qc_columns.tsv, and docs/qc_tables.md describes the
tables.

Inputs, by name (an engine that did not run has none; the empties set's names
start with empties_):
  cellsnp     cellsnp_base, cellsnp_samples, cellsnp_dp, cellsnp_ad, cellsnp_oth
  souporcell  souporcell_variants, souporcell_barcodes, souporcell_ref, souporcell_alt
  popscle     popscle_var, popscle_cel, popscle_plp
Outputs, by name: matrices and cells, and empties_matrices and empties_cells.

How each engine's files are read:
  - A MatrixMarket file is streamed in chunks of entries (qc_io.iter_mtx) into
    int32 rows and columns and int64 values. Its entries are never made into a
    dense matrix, and no Python loop runs over them. Memory follows the entry
    lines of the engine being read: about 100 bytes per line, summed over the
    engine's matrices.
  - cellSNP-lite writes an entry only for a count above 0 (DP is REF plus ALT, AD is
    ALT, OTH the other bases), and its base VCF carries each record's sums as INFO
    AD, DP and OTH. vartrix writes one line list for ref.mtx and alt.mtx together.
    A line of REF 0 and ALT 0 (a zero line) is a barcode with reads scored at the
    record whose reads, or under --umi whose UMIs, gave neither allele.
  - popscle writes no matrix. pileup.plp.gz holds one line per droplet and SNP,
    with one allele code per UMI. Its droplet and SNP numbers are read as 0-based
    positions in pileup.cel.gz and pileup.var.gz, and its first line is taken as
    its header, as popscle's reader takes it. The allele codes are not read, so
    popscle has a row in matrices.pileup.tsv and none in cells.pileup.tsv.gz.
  - The tables per barcode (and a later table per site) are sums over one set of
    stored positions per engine (Entries): the union of the positions of the
    engine's matrices, with each matrix's value there.

Nothing here stops on bad data. A check that fails is a count. A file that cannot
be parsed, or opened, gives its rows the status unreadable with their counts
empty, and the log names the fault; a file read beside such a sibling gives the
status read_sibling_unreadable, with the checks against that sibling empty. Any
other error, running out of memory among them, stops the job, so no table is
written for a file that was sound.

Run by Snakemake (`script:`), or from the command line with the same names:
  python collect_pileup_tables.py --capture-id <id> --log <file> \
      --input <name>=<path> ... --output <name>=<path> ...
"""

import argparse
import gzip
import logging
import sys
import time
import zlib

import numpy as np
import pandas as pd

import qc_io

CHUNK = 1_000_000  # entries read at a time
INT32_MAX = np.iinfo(np.int32).max
SETS = ["", "empties_"]  # input and output name prefixes of the cells and empties sets
CELLSNP_MATRICES = ["AD", "DP", "OTH"]
VARTRIX_MATRICES = ["alt", "ref"]
# The faults of a file that make its rows unreadable: it is missing or cannot be
# opened, decompressed or parsed. MemoryError is not among them, so a job that
# runs out of memory stops instead of recording a sound file as unreadable.
PARSE_ERRORS = (OSError, EOFError, ValueError, IndexError, OverflowError, zlib.error)
BANNER_CHARS = 200  # banner_raw keeps at most this many characters
MATRIX_COLUMNS = [
    "capture_id", "pileup_engine", "matrix", "matrix_status", "banner_raw",
    "n_comment_lines", "n_rows_header", "n_cols_header", "n_entries_header",
    "n_entries_lines", "n_rows_axis", "n_cols_axis", "n_cols_axis_repeated",
    "n_rows_axis_misnumbered", "n_cols_axis_misnumbered",
    "n_entries_row_out_of_range", "n_entries_col_out_of_range", "n_entries_repeated",
    "n_entries_non_integer", "n_entries_negative", "n_entries_zero",
    "n_rows_with_entry", "n_rows_with_positive", "n_cols_with_entry", "n_cols_with_positive",
    "n_entries_without_dp_entry", "n_entries_above_dp",
    "n_rows_sum_differs_from_base_info",
    "n_lines_unpaired", "n_zero_lines",
]
CELL_COLUMNS = [
    "capture_id", "pileup_engine", "barcode", "counts_status", "cellsnp_col", "vartrix_col",
    "n_sites_entry", "n_sites_ref", "n_sites_alt", "n_sites_both", "n_sites_either",
    "n_sites_other_only", "n_umi_ref", "n_umi_alt", "n_umi_other", "n_zero_lines",
]
log = logging.getLogger("collect_pileup_tables")


# --------------------------------------------------------------------------- #
# The engines' site and barcode files (the axes of their matrices)
# --------------------------------------------------------------------------- #
def _open(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else open(path, "rb")


def count_records(path):
    """Data lines of a VCF (lines not starting with #)."""
    with _open(path) as fh:
        return sum(1 for line in fh if line.strip() and not line.startswith(b"#"))


def read_lines(path):
    """The non-empty lines of a barcode list, in file order."""
    with _open(path) as fh:
        return [s for s in (line.decode().strip() for line in fh) if s]


def read_popscle_axis(path, n_fields):
    """The first `n_fields` columns of pileup.cel.gz or pileup.var.gz as text, one
    row per line after the first, which is taken as the header (as popscle's
    reader takes it), and the number of rows whose first column is not the row's
    0-based position."""
    table = pd.read_csv(path, sep="\t", header=0, usecols=range(n_fields), dtype=str,
                        keep_default_na=False)
    ids = pd.to_numeric(table.iloc[:, 0], errors="coerce").to_numpy(dtype=float)
    return table, int(np.count_nonzero(ids != np.arange(len(table))))


def first_line(path):
    """The words of a file's first line joined by one space, with characters
    that cannot be written replaced by ?; None when the file cannot be opened. A
    `.gz` file is decompressed, as qc_io reads it."""
    try:
        with (gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb")) as fh:
            line = fh.readline(4 * BANNER_CHARS)
    except PARSE_ERRORS:
        return None
    text = " ".join(line.decode("utf-8", "replace").split())
    return "".join(ch if ch.isprintable() else "?" for ch in text)[:BANNER_CHARS]


def read_base_info(path):
    """{AD, DP, OTH: int64 array with one value per record of cellSNP.base.vcf.gz,
    -1 where the record has no such INFO value}, and the number of records."""
    try:
        info = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[7],
                           dtype=str, keep_default_na=False).iloc[:, 0]
    except pd.errors.EmptyDataError:
        return {m: np.zeros(0, dtype=np.int64) for m in CELLSNP_MATRICES}, 0
    out = {}
    for m in CELLSNP_MATRICES:
        v = info.str.extract(r"(?:^|;)" + m + r"=(\d+)(?:;|$)", expand=False)
        out[m] = pd.to_numeric(v).fillna(-1).to_numpy(dtype=np.int64)
    return out, len(info)


def n_repeated(items):
    """Items after the first copy of each."""
    return len(items) - len(set(items))


# --------------------------------------------------------------------------- #
# A MatrixMarket file
# --------------------------------------------------------------------------- #
class Matrix:
    """One MatrixMarket coordinate file, read whole into arrays, with the checks
    that need only the file and its axes.

    row, col  int32 per entry line, in file order, as written (clipped to -1 and
              INT32_MAX, which leaves every in-range index as it is)
    value     int64 per entry line: the value where it is a whole number above or
              equal to 0, else 0, so a bad value adds nothing to a sum
    ok        the lines whose row and column are on the axes
    key       (row - 1) * n_cols + (col - 1) of the lines in ok, in file order
    """

    def __init__(self, path, n_rows, n_cols):
        head = qc_io.read_mtx_header(path)
        rows, cols, vals = [], [], []
        n_bad = {"non_integer": 0, "negative": 0, "zero": 0}
        for r, c, v in qc_io.iter_mtx(path, chunk_size=CHUNK, values="float"):
            whole = np.isfinite(v) & (np.floor(v) == v)
            n_bad["non_integer"] += int(np.count_nonzero(~whole))
            n_bad["negative"] += int(np.count_nonzero(v < 0))
            n_bad["zero"] += int(np.count_nonzero(v == 0))
            rows.append(np.clip(r, -1, INT32_MAX).astype(np.int32))
            cols.append(np.clip(c, -1, INT32_MAX).astype(np.int32))
            vals.append(np.where(whole & (v > 0), np.minimum(v, 2.0 ** 62), 0).astype(np.int64))
        self.row = np.concatenate(rows) if rows else np.zeros(0, dtype=np.int32)
        self.col = np.concatenate(cols) if cols else np.zeros(0, dtype=np.int32)
        self.value = np.concatenate(vals) if vals else np.zeros(0, dtype=np.int64)
        self.n_rows, self.n_cols = n_rows, n_cols
        in_rows = (self.row >= 1) & (self.row <= n_rows)
        in_cols = (self.col >= 1) & (self.col <= n_cols)
        self.ok = in_rows & in_cols
        self.key = ((self.row[self.ok].astype(np.int64) - 1) * n_cols
                    + (self.col[self.ok].astype(np.int64) - 1))
        self.ok_value = self.value[self.ok]
        rr, cc = self.row[self.ok], self.col[self.ok]
        positive = self.ok_value > 0
        sorted_key = np.sort(self.key)
        self.checks = {
            "n_comment_lines": head.n_header_lines - 2,  # all but the banner and size line
            "n_rows_header": head.n_rows,
            "n_cols_header": head.n_cols,
            "n_entries_header": head.n_entries,
            "n_entries_lines": len(self.row),
            "n_entries_row_out_of_range": int(np.count_nonzero(~in_rows)),
            "n_entries_col_out_of_range": int(np.count_nonzero(~in_cols)),
            "n_entries_repeated": int(np.count_nonzero(sorted_key[1:] == sorted_key[:-1])),
            "n_entries_non_integer": n_bad["non_integer"],
            "n_entries_negative": n_bad["negative"],
            "n_entries_zero": n_bad["zero"],
            "n_rows_with_entry": _n_distinct(rr, n_rows),
            "n_rows_with_positive": _n_distinct(rr[positive], n_rows),
            "n_cols_with_entry": _n_distinct(cc, n_cols),
            "n_cols_with_positive": _n_distinct(cc[positive], n_cols),
        }

    def row_sums(self):
        """The sum of the in-range values of each row of the axis."""
        sums = np.bincount(self.row[self.ok].astype(np.int64) - 1, weights=self.ok_value,
                           minlength=self.n_rows)
        return np.rint(sums).astype(np.int64)

    def sorted_entries(self):
        """(keys, values) of the in-range entries, sorted by key."""
        order = np.argsort(self.key, kind="stable")
        return self.key[order], self.ok_value[order]


def _n_distinct(index, n):
    """How many of 1..n occur in `index`."""
    if not len(index):
        return 0
    return int(np.count_nonzero(np.bincount(index, minlength=n + 1)[1:]))


def within(sub, sup):
    """(entries of `sub` at a position `sup` has no entry, entries of `sub` above
    the value `sup` holds at that position), over in-range entries."""
    keys, values = sup.sorted_entries()
    if not len(keys):
        return len(sub.key), 0
    i = np.searchsorted(keys, sub.key)
    i_in = np.minimum(i, len(keys) - 1)
    found = (i < len(keys)) & (keys[i_in] == sub.key)
    above = sub.ok_value[found] > values[i_in[found]]
    return int(np.count_nonzero(~found)), int(np.count_nonzero(above))


def unpaired_lines(a, b):
    """Line numbers at which two files name different positions, plus the lines
    one file has beyond the other's last line."""
    n = min(len(a.row), len(b.row))
    differ = (a.row[:n] != b.row[:n]) | (a.col[:n] != b.col[:n])
    return int(np.count_nonzero(differ)) + abs(len(a.row) - len(b.row))


def union_values(matrices):
    """(positions, [values of each matrix at them]) over the union of the
    matrices' in-range positions. A position written twice in one matrix sums."""
    keys = np.concatenate([m.key for m in matrices])
    positions, inverse = np.unique(keys, return_inverse=True)
    out, start = [], 0
    for m in matrices:
        idx = inverse[start:start + len(m.key)]
        start += len(m.key)
        out.append(np.rint(np.bincount(idx, weights=m.ok_value,
                                       minlength=len(positions))).astype(np.int64))
    return positions, out


class Entries:
    """An engine's stored positions: the union of its matrices' in-range
    positions, with REF, ALT and other-base molecules at each (other is None
    for vartrix, which counts no other base). cellSNP-lite's REF is DP minus AD,
    taken as 0 where AD is above DP. A position is (row - 1) * n_cols + (col - 1),
    so a table per barcode sums by `col` and a table per site by
    positions // n_cols."""

    def __init__(self, positions, n_cols, ref, alt, other=None):
        self.positions, self.n_cols = positions, n_cols
        self.ref, self.alt, self.other = ref, alt, other

    @property
    def col(self):
        """The 0-based barcode column of each position."""
        return self.positions % self.n_cols if self.n_cols else self.positions


def cell_rows(capture_id, engine, barcodes, entries):
    """cells.pileup rows: one per distinct barcode of the engine's barcode file, at
    its first column, with the counts of every column that names it. Without
    entries (a matrix could not be read) the counts are empty and the rows say
    unreadable. A barcode with no entry has zeros."""
    n = len(barcodes)
    col_name = "cellsnp_col" if engine == "cellsnp" else "vartrix_col"
    frame = pd.DataFrame({"barcode": barcodes, col_name: np.arange(1, n + 1, dtype=np.int64)})
    counts = []
    if entries is not None:
        col = entries.col
        has_ref, has_alt = entries.ref > 0, entries.alt > 0

        def sites(mask=None):
            return np.bincount(col if mask is None else col[mask], minlength=n)

        def umis(values):
            return np.rint(np.bincount(col, weights=values, minlength=n)).astype(np.int64)

        found = {"n_sites_entry": sites(), "n_sites_ref": sites(has_ref),
                 "n_sites_alt": sites(has_alt), "n_sites_both": sites(has_ref & has_alt),
                 "n_sites_either": sites(has_ref | has_alt),
                 "n_umi_ref": umis(entries.ref), "n_umi_alt": umis(entries.alt)}
        if entries.other is not None:
            found["n_sites_other_only"] = sites((entries.other > 0) & ~has_ref & ~has_alt)
            found["n_umi_other"] = umis(entries.other)
        else:
            found["n_zero_lines"] = sites(~has_ref & ~has_alt)
        for c, v in found.items():
            frame[c] = v
        counts = list(found)
    if frame["barcode"].duplicated().any():
        frame = frame.groupby("barcode", sort=False, as_index=False).agg(
            {col_name: "min", **{c: "sum" for c in counts}})
    frame["capture_id"] = capture_id
    frame["pileup_engine"] = engine
    frame["counts_status"] = "counted" if entries is not None else "unreadable"
    return frame.reindex(columns=CELL_COLUMNS)


# --------------------------------------------------------------------------- #
# The engines
# --------------------------------------------------------------------------- #
def _row(capture_id, engine, matrix, status="unreadable", **values):
    row = dict.fromkeys(MATRIX_COLUMNS)
    row.update(capture_id=capture_id, pileup_engine=engine, matrix=matrix,
               matrix_status=status)
    row.update(values)
    return row


def _failed(what, path):
    """Log the exception being handled; the caller writes the rows unreadable."""
    log.warning("%s could not be read (%s): %s", what, path, sys.exc_info()[1],
                exc_info=True)


def cellsnp_rows(capture_id, files):
    """The AD, DP and OTH rows of a cellSNP-lite pileup, and its cell rows (None
    when its site or barcode file could not be read)."""
    banners = {m: {"banner_raw": first_line(files[m.lower()])} for m in CELLSNP_MATRICES}
    try:
        info, n_rows = read_base_info(files["base"])
        barcodes = read_lines(files["samples"])
    except PARSE_ERRORS:
        _failed("the cellsnp site or barcode file", files["base"])
        return [_row(capture_id, "cellsnp", m, **banners[m]) for m in CELLSNP_MATRICES], None
    axes = {"n_rows_axis": n_rows, "n_cols_axis": len(barcodes),
            "n_cols_axis_repeated": n_repeated(barcodes)}
    mats = {}
    for m in CELLSNP_MATRICES:
        try:
            mats[m] = Matrix(files[m.lower()], n_rows, len(barcodes))
        except PARSE_ERRORS:
            _failed("cellsnp " + m, files[m.lower()])
    rows = []
    for m in CELLSNP_MATRICES:
        if m not in mats:
            rows.append(_row(capture_id, "cellsnp", m, **banners[m], **axes))
            continue
        status = "read"
        extra = {"n_rows_sum_differs_from_base_info": int(np.count_nonzero(
            mats[m].row_sums() != info[m]))}
        if m == "AD":  # AD's checks against DP need DP
            if "DP" in mats:
                without, above = within(mats["AD"], mats["DP"])
                extra.update(n_entries_without_dp_entry=without, n_entries_above_dp=above)
            else:
                status = "read_sibling_unreadable"
        rows.append(_row(capture_id, "cellsnp", m, status, **banners[m], **axes,
                         **mats[m].checks, **extra))
    entries = None
    if len(mats) == len(CELLSNP_MATRICES):
        positions, (dp, ad, oth) = union_values([mats["DP"], mats["AD"], mats["OTH"]])
        entries = Entries(positions, len(barcodes), np.maximum(dp - ad, 0), ad, oth)
    return rows, cell_rows(capture_id, "cellsnp", barcodes, entries)


def souporcell_rows(capture_id, files):
    """The ref and alt rows of a vartrix pileup, and its cell rows (None when its
    site or barcode file could not be read)."""
    banners = {m: {"banner_raw": first_line(files[m])} for m in VARTRIX_MATRICES}
    try:
        n_rows = count_records(files["variants"])
        barcodes = read_lines(files["barcodes"])
    except PARSE_ERRORS:
        _failed("the souporcell site or barcode file", files["variants"])
        return [_row(capture_id, "souporcell", m, **banners[m])
                for m in VARTRIX_MATRICES], None
    axes = {"n_rows_axis": n_rows, "n_cols_axis": len(barcodes),
            "n_cols_axis_repeated": n_repeated(barcodes)}
    mats = {}
    for m in VARTRIX_MATRICES:
        try:
            mats[m] = Matrix(files[m], n_rows, len(barcodes))
        except PARSE_ERRORS:
            _failed("souporcell " + m, files[m])
    pair, status, entries = {}, "read_sibling_unreadable", None  # the pair needs both
    if len(mats) == 2:
        positions, (ref, alt) = union_values([mats["ref"], mats["alt"]])
        entries = Entries(positions, len(barcodes), ref, alt)
        pair = {"n_lines_unpaired": unpaired_lines(mats["ref"], mats["alt"]),
                "n_zero_lines": int(np.count_nonzero((ref == 0) & (alt == 0)))}
        status = "read"
    rows = [_row(capture_id, "souporcell", m, status, **banners[m], **axes,
                 **mats[m].checks, **pair)
            if m in mats else _row(capture_id, "souporcell", m, **banners[m], **axes)
            for m in VARTRIX_MATRICES]
    return rows, cell_rows(capture_id, "souporcell", barcodes, entries)


def popscle_rows(capture_id, files):
    """The plp row of a popscle pileup: its droplet and SNP numbers against
    pileup.cel.gz and pileup.var.gz, and those two files' own numbering. popscle
    has no cell rows: its allele codes are not read."""
    banner = {"banner_raw": first_line(files["plp"])}
    try:
        var, var_misnumbered = read_popscle_axis(files["var"], 1)
        cel, cel_misnumbered = read_popscle_axis(files["cel"], 2)
    except PARSE_ERRORS:
        _failed("the popscle site or droplet file", files["var"])
        return [_row(capture_id, "popscle", "plp", **banner)], None
    n_rows, n_cols = len(var), len(cel)
    barcodes = cel.iloc[:, 1].tolist()
    axes = {"n_rows_axis": n_rows, "n_cols_axis": n_cols,
            "n_cols_axis_repeated": n_repeated(barcodes),
            "n_rows_axis_misnumbered": var_misnumbered,
            "n_cols_axis_misnumbered": cel_misnumbered}
    try:
        n_lines = row_oor = col_oor = 0
        keys, snps, droplets = [], [], []
        reader = pd.read_csv(files["plp"], sep="\t", header=0, usecols=[0, 1], dtype=str,
                             keep_default_na=False, chunksize=CHUNK)
        with reader:
            for chunk in reader:
                d = pd.to_numeric(chunk.iloc[:, 0], errors="coerce").to_numpy(dtype=float)
                s = pd.to_numeric(chunk.iloc[:, 1], errors="coerce").to_numpy(dtype=float)
                d_ok = np.isfinite(d) & (np.floor(d) == d) & (d >= 0) & (d < n_cols)
                s_ok = np.isfinite(s) & (np.floor(s) == s) & (s >= 0) & (s < n_rows)
                n_lines += len(d)
                row_oor += int(np.count_nonzero(~s_ok))
                col_oor += int(np.count_nonzero(~d_ok))
                ok = d_ok & s_ok
                snps.append(s[ok].astype(np.int64))
                droplets.append(d[ok].astype(np.int64))
                keys.append(snps[-1] * n_cols + droplets[-1])
    except PARSE_ERRORS:
        _failed("popscle plp", files["plp"])
        return [_row(capture_id, "popscle", "plp", **banner, **axes)], None
    key = np.sort(np.concatenate(keys)) if keys else np.zeros(0, dtype=np.int64)
    snp = np.concatenate(snps) if snps else key
    droplet = np.concatenate(droplets) if droplets else key
    return [_row(capture_id, "popscle", "plp", "read", **banner, **axes,
                 n_entries_lines=n_lines,
                 n_entries_row_out_of_range=row_oor, n_entries_col_out_of_range=col_oor,
                 n_entries_repeated=int(np.count_nonzero(key[1:] == key[:-1])),
                 n_rows_with_entry=_n_distinct(snp + 1, n_rows),
                 n_cols_with_entry=_n_distinct(droplet + 1, n_cols))], None


ENGINES = [  # (name, input names after the engine prefix, reader)
    ("cellsnp", ["base", "samples", "dp", "ad", "oth"], cellsnp_rows),
    ("popscle", ["var", "cel", "plp"], popscle_rows),
    ("souporcell", ["variants", "barcodes", "ref", "alt"], souporcell_rows),
]


def collect(capture_id, inputs, outputs):
    """Write each barcode set's tables from the engines whose inputs are given."""
    for prefix in SETS:
        wanted = {u: outputs[prefix + u] for u in ["matrices", "cells"] if prefix + u in outputs}
        if not wanted:
            continue
        rows, cells = [], []
        for engine, names, reader in ENGINES:
            files = {n: inputs.get(prefix + engine + "_" + n) for n in names}
            if not all(files.values()):
                continue
            t0 = time.time()
            engine_rows, engine_cells = reader(capture_id, files)
            rows += engine_rows
            if engine_cells is not None:
                cells.append(engine_cells)
            log.info("%s%s read in %.1f s", prefix or "cells_", engine, time.time() - t0)
        tables = {"matrices": pd.DataFrame(rows, columns=MATRIX_COLUMNS),
                  "cells": pd.concat(cells, ignore_index=True) if cells
                  else pd.DataFrame(columns=CELL_COLUMNS)}
        for unit, path in wanted.items():
            n = qc_io.write_table(tables[unit], path)
            log.info("wrote %s (%d rows)", path, n)


def _pairs(items):
    out = {}
    for item in items or []:
        name, _, path = item.partition("=")
        out[name] = path
    return out


def main():
    if "snakemake" in globals():
        smk = globals()["snakemake"]
        capture_id = smk.wildcards.capture_id
        inputs, outputs = dict(smk.input.items()), dict(smk.output.items())
        log_file = smk.log[0]
    else:
        p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
        p.add_argument("--capture-id", required=True)
        p.add_argument("--input", action="append", metavar="NAME=PATH")
        p.add_argument("--output", action="append", metavar="NAME=PATH")
        p.add_argument("--log", required=True)
        a = p.parse_args()
        capture_id, inputs, outputs, log_file = a.capture_id, _pairs(a.input), \
            _pairs(a.output), a.log
    logging.basicConfig(filename=log_file, filemode="w", level=logging.INFO,
                        format="%(levelname)s %(message)s")
    collect(capture_id, inputs, outputs)


main()
