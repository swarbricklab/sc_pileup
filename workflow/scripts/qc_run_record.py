"""The run record of one capture (rule qc_run_record): run.json.

It says what this QC run is and what it read, in two parts kept apart:

  collector  What this QC run is: the module's commit and whether its tracked
             files differ from it (read at run time from the module's own
             checkout), the consumer's commit if the config gives one, and the
             config as this run resolved it for the capture, images included.
             None of it is a fact about the run that made the engine outputs.
  products   What is on disk, read now: the site VCF's three digests (copied
             from panel.pileup.json, never computed again), the contig order
             of its header and of its records, each against the BAM's header,
             and for each barcode set and each engine with
             kept outputs the digest and line count of every file read, the
             row and barcode axes, each matrix's size line against those axes,
             and the producer's facts where a kept log gives them; for the
             empties set also how its barcodes were chosen
             (qc_empties_selection.selection_block). A fact no kept file
             gives is written "unavailable_in_source_run".

Then `tables` lists each QC table of the capture with its rows, digest and
domain, `qc_files` each other declared QC file with its digest, and `run_id`
names the run by the parts known before any output is written, paths left out
(docs/qc_tables.md, "The run record").

The record holds no time stamp and no path but those the config gives as
written, so two runs over the same files write the same bytes. It reads kept
files only, and every check is a recorded value: nothing here stops the run on
what it finds.

Outside Snakemake: no command line; main() takes the same arguments the rule
passes.
"""

import json
import os
import re
import resource
import subprocess
import sys
import time

import numpy as np
import pandas as pd

import qc_empties_selection
import qc_io

MODULE = "sc_pileup"
UNITS_VERSION = 1
UNAVAILABLE = "unavailable_in_source_run"
NOT_SUPPLIED = "not_supplied"
# The commit keys, left out of run_id here and of the golden comparison
# (.tests/integration/compare_golden.py, SKIP_JSON_KEYS) at every level.
COMMIT_KEYS = ("git_commit", "git_dirty", "consumer_commit")
# The config keys that hold a path as configured: kept in the record and left
# out of run_id, since a path differs between clones and the files it names are
# named by their digests.
PATH_KEYS = ("inputs", "common_sites")
# Options of popscle's own log that name a per-chromosome temporary file.
POPSCLE_CHUNK_OPTIONS = ("sam", "vcf", "out")
# The row map's table (rules qc_row_map, qc_row_map_empties), in each set's folder.
ROW_MAP = "rows.pileup.tsv.gz"


# --------------------------------------------------------------------------- #
# The collector
# --------------------------------------------------------------------------- #
def _git(args, cwd):
    env = dict(os.environ, GIT_OPTIONAL_LOCKS="0", LC_ALL="C")
    res = subprocess.run(["git", "-C", cwd] + args, capture_output=True, text=True,
                         timeout=120, env=env)
    if res.returncode != 0:
        raise RuntimeError(res.stderr.strip())
    return res.stdout


def module_commit(module_dir):
    """(git_commit, git_dirty) of the module's own checkout: the commit at HEAD
    and whether a tracked file differs from it (untracked files do not count).
    "unavailable" when module_dir is not the top of a git checkout (a copy, an
    archive, or a folder inside another repository) or git cannot read it (a
    checkout another user owns, for one), with the reason in git_dirty. git
    reads the index without writing it."""
    try:
        top = _git(["rev-parse", "--show-toplevel"], module_dir).strip()
        if os.path.realpath(top) != os.path.realpath(module_dir):
            return "unavailable", "unavailable: not the top of a git checkout"
        commit = _git(["rev-parse", "HEAD"], module_dir).strip()
        status = _git(["status", "--porcelain", "--untracked-files=no"], module_dir)
        return commit, bool(status.strip())
    except (OSError, RuntimeError, subprocess.SubprocessError):
        return "unavailable", "unavailable: git could not read the checkout"


# --------------------------------------------------------------------------- #
# Files
# --------------------------------------------------------------------------- #
def file_entry(path):
    """The digest of a file's content (decompressed for `.gz`) and its line
    count, from one read."""
    sha, n_lines = qc_io.sha256_and_lines(path)
    return {"sha256": sha, "n_lines": n_lines}


def list_digest(items):
    """sha256 of `items` written one per line, each line ending in `\\n`: the
    byte layout of a barcode list file."""
    return qc_io.sha256_bytes("".join(x + "\n" for x in items).encode())


def axis_against_list(axis, listed):
    """How an engine's barcode axis relates to the barcode list it was given.

    order_against_list: `same` when the axis holds its barcodes in the list's
    order (as a subsequence when the members differ), else `sorted` when it is
    in byte order, else `other`. The members are compared as sets."""
    a = pd.Index(axis)
    first = pd.Index(listed)[~pd.Index(listed).duplicated()]
    pos = first.get_indexer(a)
    found = pos[pos >= 0]
    in_list_order = bool(np.all(np.diff(found) > 0)) if len(found) > 1 else True
    in_byte_order = bool(pd.Series(axis, dtype=object).is_monotonic_increasing)
    order = "same" if in_list_order else ("sorted" if in_byte_order else "other")
    axis_set, list_set = set(axis), set(listed)
    return {
        "order_against_list": order,
        "members_equal_list": axis_set == list_set,
        "n_not_in_list": len(axis_set - list_set),
        "n_list_not_in_axis": len(list_set - axis_set),
        "n_repeated": len(axis) - len(axis_set),
    }


def barcode_block(barcodes, file_sha=None):
    """The ordered and the member digest of a barcode axis. file_sha is the
    file's own digest where the axis is a whole file; otherwise the axis is
    digested in a list file's byte layout."""
    return {
        "n_barcodes": len(barcodes),
        "barcode_axis_sha256": file_sha or list_digest(barcodes),
        "barcode_members_sha256": list_digest(sorted(set(barcodes))),
    }


# --------------------------------------------------------------------------- #
# What the producers' kept logs say
# --------------------------------------------------------------------------- #
def _read_logs(paths):
    """{path: text} of the logs that exist, in the order given."""
    out = {}
    for p in paths:
        if os.path.isfile(p):
            with open(p, errors="replace") as fh:
                out[p] = fh.read()
    return out


def _producer(logs, expected, facts):
    """The producer block. log_sha256 is keyed by the log's file name. A log
    holds the times of its run, so its digest changes with every run and the
    golden comparison leaves it out."""
    return {
        "n_logs_expected": expected,
        "n_logs_read": len(logs),
        "log_sha256": {os.path.basename(p): qc_io.sha256_bytes(t.encode())
                       for p, t in logs.items()},
        "version": facts.pop("version", UNAVAILABLE),
        "options": facts.pop("options", UNAVAILABLE),
        "bam": facts.pop("bam", UNAVAILABLE),
        "from_logs": facts,
    }


def cellsnp_producer(paths):
    """cellsnp-lite 1.2.2 logs no version and no option list. Its log gives
    the count of records it loaded from the site VCF ("fetching N candidate
    variants"), the count of barcodes it was given ("mode 1a: fetch given SNPs
    in N single cells"), whether --maxDEPTH 0 lifted the depth cap ("Max depth
    set to maximum value") and whether it finished ("All Done!").
    A log that does not open with cellsnp-lite's own start line (a placeholder,
    another tool's) gives no fact; it is still counted and digested."""
    logs = _read_logs(paths)
    facts = {"n_candidate_variants": UNAVAILABLE, "n_barcodes": UNAVAILABLE,
             "max_depth_unlimited": UNAVAILABLE, "finished": UNAVAILABLE}
    for text in logs.values():
        if not text.startswith("[I::main] start time: "):
            continue
        m = re.search(r"fetching (\d+) candidate variants", text)
        if m:
            facts["n_candidate_variants"] = int(m.group(1))
        m = re.search(r"fetch given SNPs in (\d+) single cells", text)
        if m:
            facts["n_barcodes"] = int(m.group(1))
        facts["max_depth_unlimited"] = "Max depth set to maximum value" in text
        facts["finished"] = "All Done!" in text
    return _producer(logs, len(paths), facts)


def souporcell_producer(scan_log, vartrix_log):
    """The covered-variant scan (scripts/covered_variants.sh) writes the first
    line of `samtools --version` to its log. vartrix, at the default
    --log-level error, logs no version and no option; its log holds htslib's
    warnings only."""
    scan = _read_logs([scan_log])
    vartrix = _read_logs([vartrix_log])
    facts = {"scan_samtools_version": UNAVAILABLE}
    for text in scan.values():
        m = re.search(r"^samtools (\S+)$", text, re.M)
        if m:
            facts["scan_samtools_version"] = m.group(1)
    logs = dict(scan)
    logs.update(vartrix)
    return _producer(logs, 2, facts)


def popscle_options(text):
    """The options popscle dsc-pileup prints as in effect ("Ones with [] are in
    effect"), without those that name a per-chromosome temporary file."""
    m = re.search(r"Ones with \"\[\]\" are in effect:\n(.*?)\n\s*\n", text, re.S)
    if not m:
        return None
    found = re.findall(r"--([\w-]+) \[([^\]]*)\]", m.group(1))
    return {k: v for k, v in found if k not in POPSCLE_CHUNK_OPTIONS}


def popscle_producer(paths):
    """popscle dsc-pileup prints the options in effect and the markers it read,
    once per chromosome, and no version. The BAM it read is a temporary
    per-chromosome cut of the capture's BAM, so the logs do not name the
    capture's BAM."""
    logs = _read_logs(paths)
    facts = {"n_markers_read": UNAVAILABLE, "options_agree_across_logs": UNAVAILABLE}
    options = [o for o in (popscle_options(t) for t in logs.values()) if o is not None]
    if options:
        facts["options"] = options[0]
        facts["options_agree_across_logs"] = all(o == options[0] for o in options)
    markers = [re.search(r"Finished reading (\d+) markers", t) for t in logs.values()]
    if logs and len(logs) == len(paths) and all(markers):
        facts["n_markers_read"] = sum(int(m.group(1)) for m in markers)
    return _producer(logs, len(paths), facts)


# --------------------------------------------------------------------------- #
# The products
# --------------------------------------------------------------------------- #
def vcf_header_contigs(path):
    """The IDs of the ##contig lines of a VCF's header (`.gz` aware), in header
    order, each once: the order htslib numbers them in, which popscle
    dsc-pileup compares with the BAM's @SQ order. It stops at the first
    record."""
    ids = []
    with qc_io._open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            m = re.match(r"##contig=<(?:.*,)?ID=([^,>]+)", line)
            if m:
                ids.append(m.group(1))
    return list(dict.fromkeys(ids))


def panel_block(panel_json, panel_records, header_contigs):
    """The site VCF, from the panel files of rule qc_panel_records: the three
    digests and the bcftools version as panel.pileup.json gives them, the
    records cellsnp-lite can load, the contigs of its header's ##contig lines,
    and the contigs in the order the records first name them."""
    with open(panel_json) as fh:
        p = json.load(fh)
    cols = pd.read_csv(panel_records, sep="\t", usecols=["chrom", "cellsnp_loadable"],
                       dtype={"chrom": "category", "cellsnp_loadable": "category"},
                       keep_default_na=False, na_filter=False)
    codes = cols["chrom"].cat.codes.to_numpy()
    order = [str(c) for c in pd.unique(cols["chrom"])]
    n_blocks = int((codes[1:] != codes[:-1]).sum()) + 1 if len(codes) else 0
    return {
        "panel_records_source": "rebuilt",
        "n_records": p["n_records"],
        "n_samples": p["n_samples"],
        "site_axis_sha256": p["site_axis_sha256"],
        "panel_samples_sha256": p["panel_samples_sha256"],
        "panel_records_sha256": p["panel_records_sha256"],
        "bcftools_version": p["bcftools_version"],
        "n_records_cellsnp_loadable": int((cols["cellsnp_loadable"] == "true").sum()),
        "n_vcf_header_contigs": len(header_contigs),
        "vcf_header_contig_list_sha256": list_digest(header_contigs),
        "record_contig_order": order,
        "contigs_in_one_block_each": n_blocks == len(order),
    }


def bam_block(header_path, panel, header_contigs, object_id):
    """The BAM's header as `samtools view -H --no-PG` prints it, and two contig
    orders against the order of its @SQ lines: the site VCF's header, as
    popscle dsc-pileup checks it, and the panel's records."""
    with open(header_path, "rb") as fh:
        header = fh.read()
    names = [f[3:] for line in header.decode(errors="replace").splitlines()
             if line.startswith("@SQ\t") for f in line.split("\t") if f.startswith("SN:")]
    # The header order (popscle's check): walking the @SQ lines in order, the
    # VCF header's position of each contig it lists rises, and one at least is
    # listed. popscle stops before reading a record when it does not.
    vcf_rank = {c: i for i, c in enumerate(header_contigs)}
    shared = [vcf_rank[n] for n in names if n in vcf_rank]
    # The record order: every contig the records name is in the BAM's header,
    # the records of each contig form one block, and the blocks follow @SQ.
    rank = {n: i for i, n in enumerate(names)}
    order = panel["record_contig_order"]
    ranks = [rank[c] for c in order if c in rank]
    missing = [c for c in order if c not in rank]
    return {
        "header_sha256": qc_io.sha256_bytes(header),
        "n_header_lines": header.count(b"\n"),
        "n_contigs": len(names),
        "contig_list_sha256": list_digest(names),
        "n_vcf_header_contigs_in_bam": len(shared),
        "vcf_header_contig_order_matches_bam": bool(
            shared and all(a < b for a, b in zip(shared, shared[1:]))),
        "record_contigs_not_in_bam": missing,
        "record_contig_order_matches_bam": bool(
            not missing and panel["contigs_in_one_block_each"]
            and all(a < b for a, b in zip(ranks, ranks[1:]))),
        "object_id": object_id or NOT_SUPPLIED,
    }


def engine_block(engine, spec, listed, panel):
    """One engine's kept files in one barcode set: each file's digest and line
    count, the row axis, the barcode axis against the barcode list, each
    matrix's size line against the axes, and the producer's facts."""
    files = {os.path.basename(p): file_entry(p) for p in spec["files"]}
    rows_path = spec["rows"]
    rows_file = os.path.basename(rows_path)
    head = qc_io.count_leading_lines(rows_path, "#")
    n_rows = files[rows_file]["n_lines"] - head
    bc_path = spec["barcodes"]
    bc_file = os.path.basename(bc_path)
    if engine == "popscle":
        barcodes = qc_io.read_popscle_barcodes(bc_path)
        bc = barcode_block(barcodes)
    else:
        barcodes = qc_io.read_barcode_list(bc_path)
        bc = barcode_block(barcodes, files[bc_file]["sha256"])
    bc.update(axis_against_list(barcodes, listed))
    block = {
        "files": files,
        "row_axis": {"file": rows_file, "n_rows": n_rows, "n_header_lines": head},
        "barcode_axis": dict(file=bc_file, **bc),
        "matrices": {},
    }
    for p in spec.get("matrices", []):
        h = qc_io.read_mtx_header(p)
        name = os.path.basename(p)
        block["matrices"][name] = {
            "n_rows": h.n_rows,
            "n_cols": h.n_cols,
            "n_entries": h.n_entries,
            "rows_equal_row_axis": h.n_rows == n_rows,
            "cols_equal_barcode_axis": h.n_cols == len(barcodes),
            "entries_equal_lines": h.n_entries == files[name]["n_lines"] - h.n_header_lines,
        }
    logs = spec.get("logs", [])
    if engine == "cellsnp":
        block["producer"] = cellsnp_producer(logs)
        n = block["producer"]["from_logs"]["n_candidate_variants"]
        block["producer"]["from_logs"]["n_candidate_variants_equal_panel_loadable"] = (
            UNAVAILABLE if n == UNAVAILABLE else n == panel["n_records_cellsnp_loadable"])
    elif engine == "souporcell":
        block["producer"] = souporcell_producer(*logs)
    else:
        block["producer"] = popscle_producer(logs)
    return block


def contig_order_matches(chroms, panel_order):
    """True when the contigs of `chroms` (one per row, in file order) each
    form one block and come in the order the panel first names them."""
    order = list(pd.unique(np.asarray(chroms, dtype=object)))
    n_blocks = int((chroms[1:] != chroms[:-1]).sum()) + 1 if len(chroms) else 0
    rank = {c: i for i, c in enumerate(panel_order)}
    ranks = [rank.get(c, -1) for c in order]
    return bool(n_blocks == len(order) and -1 not in ranks
                and all(a < b for a, b in zip(ranks, ranks[1:])))


def row_map_summary(path, panel_order):
    """{engine: rows of the row map (rows.pileup.tsv.gz) by mapping status}.
    n_rows_resolved_unique counts the rows a sum by panel record may take, one
    per panel record, since the walk resolves a record as unique once.
    contig_order_matches_panel says whether the engine's file lists its
    contigs in the panel's order; the walk itself goes contig by contig."""
    words = sorted(qc_io.table_spec("rows.pileup").values["mapping_status"])
    t = pd.read_csv(path, sep="\t", usecols=["pileup_engine", "chrom", "mapping_status"],
                    dtype=str, keep_default_na=False, na_filter=False)
    out = {}
    for engine, g in t.groupby("pileup_engine"):
        counts = g["mapping_status"].value_counts()
        by = {w: int(counts.get(w, 0)) for w in words}
        out[engine] = {"n_rows": len(g), "n_rows_by_status": by,
                       "n_rows_resolved_unique": by["unique"],
                       "contig_order_matches_panel": contig_order_matches(
                           g["chrom"].to_numpy(dtype=object), panel_order)}
    return out


def table_entry(path, domain):
    """A QC table: its rows (lines after the header), digest and domain."""
    sha, n_lines = qc_io.sha256_and_lines(path)
    return {"n_rows": max(n_lines - 1, 0), "sha256": sha, "domain": domain}


def _without(obj, keys):
    """obj with the given keys left out at every level of its dicts."""
    if isinstance(obj, dict):
        return {k: _without(v, keys) for k, v in obj.items() if k not in keys}
    return obj


def run_id(record):
    """A short digest of what is known before any output is written: the
    module, the units version, the capture, the config as resolved, and the
    inputs' identities (the site VCF's digests and its header's contig list,
    each barcode list's digest, and the BAM's header digest and object id).
    The commit keys, the configured paths (PATH_KEYS), the engine outputs and
    the QC files are left out."""
    products = record["products"]
    inputs = {
        "panel": {k: products["panel"][k] for k in (
            "n_records", "site_axis_sha256", "panel_samples_sha256",
            "panel_records_sha256", "bcftools_version", "vcf_header_contig_list_sha256")},
        "bam": {k: products["bam"][k] for k in ("header_sha256", "object_id")},
        "barcode_lists": {s: b["barcode_list"]["barcode_axis_sha256"]
                          for s, b in products["barcode_sets"].items()},
    }
    collector = _without(record["collector"], COMMIT_KEYS + PATH_KEYS)
    named = {"module": record["module"], "units_version": record["units_version"],
             "capture_id": record["capture_id"], "platform": record["platform"],
             "collector": collector, "inputs": inputs}
    text = json.dumps(named, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return qc_io.sha256_bytes(text.encode())[:16]


def main(capture_id, platform, spec, inputs, output, module_dir, consumer_commit, log):
    """spec: the rule's params.record (config, barcode_sets, tables, qc_files,
    bam_object_id); inputs: {panel, panel_records, sites_vcf, bam_header}."""
    t0 = time.time()
    commit, dirty = module_commit(module_dir)
    header_contigs = vcf_header_contigs(inputs["sites_vcf"])
    panel = panel_block(inputs["panel"], inputs["panel_records"], header_contigs)
    products = {
        "panel": panel,
        "bam": bam_block(inputs["bam_header"], panel, header_contigs,
                         spec["bam_object_id"]),
        "barcode_sets": {},
    }
    tables = {rel: path for rel, _, path in spec["tables"]}
    for set_name, s in spec["barcode_sets"].items():
        row_map = tables.get(ROW_MAP if set_name == "cells" else set_name + "/" + ROW_MAP)
        row_maps = row_map_summary(row_map, panel["record_contig_order"]) if row_map else {}
        listed = qc_io.read_barcode_list(s["barcode_list"])
        sha, _ = qc_io.sha256_and_lines(s["barcode_list"])
        block = {"barcode_list": dict(source=s["source"], **barcode_block(listed, sha)),
                 "engines": {}}
        block["barcode_list"]["n_repeated"] = len(listed) - len(set(listed))
        for engine, e in s["engines"].items():
            block["engines"][engine] = engine_block(engine, e, listed, panel)
            if row_map:
                summary = row_maps.get(engine) or {
                    "n_rows": 0, "n_rows_resolved_unique": 0,
                    "contig_order_matches_panel": True,
                    "n_rows_by_status": {w: 0 for w in sorted(qc_io.table_spec(
                        "rows.pileup").values["mapping_status"])}}
                summary["n_rows_equal_row_axis"] = (
                    summary["n_rows"] == block["engines"][engine]["row_axis"]["n_rows"])
                block["engines"][engine]["row_map"] = summary
            print(f"{set_name} {engine}: read {len(e['files'])} files", file=log, flush=True)
        if "selection" in s:
            # How the empties set was chosen, from qc_empties_selection's tables.
            sel = s["selection"]
            block["selection"] = qc_empties_selection.selection_block(
                tables[set_name + "/droplets.pileup.empties.tsv.gz"],
                tables[set_name + "/umi_bins.pileup.empties.tsv"],
                sel["summary"], sel["raw_matrix"], sel["barcode_list"], listed,
                spec["config"]["parameters"]["empties"]["umi_window"])
            print(f"{set_name} selection: checks "
                  + ", ".join(f"{k} {c['status']}" for k, c in
                              block["selection"]["checks"].items()), file=log, flush=True)
        products["barcode_sets"][set_name] = block
    record = {
        "module": MODULE,
        "units_version": UNITS_VERSION,
        "capture_id": capture_id,
        "platform": platform,
        "collector": {
            "git_commit": commit,
            "git_dirty": dirty,
            "consumer_commit": consumer_commit or NOT_SUPPLIED,
            "config": spec["config"],
        },
        "products": products,
        "tables": {rel: table_entry(path, domain) for rel, domain, path in spec["tables"]},
        "qc_files": {rel: {"sha256": qc_io.sha256_file(path)}
                     for rel, path in spec["qc_files"]},
    }
    record["run_id"] = run_id(record)
    qc_io.write_json(output, record)
    # The job's own cost, for the profile entry; the record holds none of it.
    print("run_id " + record["run_id"] + "; wall " + str(round(time.time() - t0, 1))
          + " s, CPU " + str(round(time.process_time(), 1)) + " s, peak "
          + str(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) + " KiB",
          file=log, flush=True)
    return record


if "snakemake" in globals():
    snakemake = snakemake  # noqa: F821  (injected by Snakemake)
    with open(snakemake.log[0], "w") as _log:
        main(
            snakemake.wildcards.capture_id,
            snakemake.wildcards.platform,
            snakemake.params.record,
            {k: snakemake.input[k]
             for k in ("panel", "panel_records", "sites_vcf", "bam_header")},
            snakemake.output[0],
            os.path.dirname(os.path.dirname(os.path.abspath(snakemake.scriptdir))),
            str(snakemake.config.get("consumer_commit") or ""),
            _log,
        )
elif __name__ == "__main__":
    sys.exit(__doc__)
