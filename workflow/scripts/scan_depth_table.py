"""Write the scan-depth table of one capture and its record.

Rule souporcell_scan_depth_table (rules/qc.smk) runs this script on the
per-record lines that scripts/scan_depth.sh writes (rule souporcell_scan_depth,
panel_records.pileup.scan.depth.txt.gz):

  panel_records.pileup.scan.tsv.gz  one row per panel record with a reported
                                    depth position, through qc_io.write_table;
                                    the columns are in
                                    workflow/schemas/qc_columns.tsv.
  panel_records.pileup.scan.json    the samtools version, min_cov and max_cov
                                    of the depth pass (scan_depth_pass), the
                                    records it could not test, the self-check,
                                    and the records the scan would keep or drop
                                    if it tested the record's own bases.

The self-check rebuilds the scan's output from the table. Each record with
n_scan_runs above 0 is written that many times, in panel order, and the result
must equal the record lines of the capture's variants.vcf (the scan's kept
output, which vartrix's rule copies unchanged). The comparison is on whole
record lines, genotype columns included. The JSON names a mismatch by its
CHROM, POS, REF and ALT and by the names of the fields that differ, so no
genotype is copied into it. A failed check is a recorded value: the job still
writes both files and ends without error.

The own-base rule tests a record at its own bases POS .. POS+len(REF)-1 and
keeps it once when one of them is in range (min_cov <= reads < max_cov).
"""
import gzip

import pandas as pd

import qc_io

TEXT_COLUMNS = ("chrom", "ref", "alt")
VCF_FIELDS = ("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT")
N_MISMATCHES = 5  # mismatches the JSON lists


def _open_text(path):
    """A text handle (no newline translation), gzip or plain by the magic bytes."""
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    if gz:
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def read_depth(path):
    """({name: value} of the `#` lines, frame of the per-record lines). The
    allele and contig columns are read as text as written; every other column
    as a nullable integer, empty for no value."""
    meta = {}
    with _open_text(path) as fh:
        line = fh.readline()
        while line.startswith("#"):
            name, value = line[1:].rstrip("\n").split("\t")
            meta[name] = value
            line = fh.readline()
        header = line.rstrip("\n").split("\t")
        counts = [c for c in header if c not in TEXT_COLUMNS]
        df = pd.read_csv(fh, sep="\t", header=None, names=header,
                         dtype={c: str if c in TEXT_COLUMNS else "Int64" for c in header},
                         keep_default_na=False, na_values={c: [""] for c in counts})
    return meta, df


def record_lines(path):
    """The record lines of a VCF, without their line ends."""
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                yield line.rstrip("\n")


def expected_lines(panel, runs):
    """The panel's record lines the scan writes: record i, n times, for each
    (i, n) of `runs`, in panel order (panel_record_idx is 1-based)."""
    want = iter(runs)
    nxt = next(want, None)
    out = []
    for idx, line in enumerate(record_lines(panel), start=1):
        if nxt is None:
            break
        if idx == nxt[0]:
            out.extend([line] * nxt[1])
            nxt = next(want, None)
    return out


def alleles(line):
    """CHROM:POS:REF:ALT of a record line ("" for none; a short line is padded)."""
    fields = line.split("\t") + [""] * 5
    return ":".join(fields[i] for i in (0, 1, 3, 4)) if line else ""


def differing_fields(expected, found):
    """The names of the fields where two record lines differ: the nine fixed
    VCF fields by name, any sample column as "sample columns", and "line" when
    one of the two lines is missing."""
    if not expected or not found:
        return ["line"]
    e, f = expected.split("\t"), found.split("\t")
    names = []
    for i in range(max(len(e), len(f))):
        if (e[i] if i < len(e) else None) != (f[i] if i < len(f) else None):
            name = VCF_FIELDS[i] if i < len(VCF_FIELDS) else "sample columns"
            if name not in names:
                names.append(name)
    return names


def self_check(df, panel, variants):
    runs = df.loc[df["n_scan_runs"] > 0, ["panel_record_idx", "n_scan_runs"]]
    expected = expected_lines(panel, [(int(i), int(n)) for i, n in runs.itertuples(index=False)])
    found = list(record_lines(variants))
    mismatches = []
    for i in range(max(len(expected), len(found))):
        e = expected[i] if i < len(expected) else ""
        f = found[i] if i < len(found) else ""
        if e != f:
            mismatches.append({"variants_row": i + 1, "expected": alleles(e),
                               "found": alleles(f), "differs_in": differing_fields(e, f)})
            if len(mismatches) == N_MISMATCHES:
                break
    return {
        "compared_on": "whole record lines",
        "equal": expected == found,
        "first_mismatches": mismatches,
        "n_records_expected": len(expected),
        "n_records_found": len(found),
    }


def main(sm):
    meta, df = read_depth(sm.input.depth)
    df.insert(0, "capture_id", sm.wildcards.capture_id)
    # Alleles in upper case, as the panel-record table writes them (the self-check
    # below compares the VCF's own lines, so the file's case still counts there).
    for col in ("ref", "alt"):
        df[col] = df[col].str.upper()
    qc_io.write_table(df, sm.output.table)
    kept = df["n_scan_runs"] > 0
    own = df["n_own_pos_in_range"] > 0
    record = {
        "capture_id": sm.wildcards.capture_id,
        "n_panel_records": int(meta["n_panel_records"]),
        "n_records_not_testable": int(meta["n_records_not_testable"]),
        "n_records_with_row": len(df),
        "own_base_rule": {
            "n_records_kept": int(own.sum()),
            "n_records_kept_now_dropped": int((kept & ~own).sum()),
            "n_records_dropped_now_kept": int((~kept & own).sum()),
        },
        "scan": {
            "n_records_kept": int(kept.sum()),
            "n_records_written_more_than_once": int((df["n_scan_runs"] > 1).sum()),
        },
        # This pass's own samtools and range (rule souporcell_scan_depth), not
        # those of the run that wrote variants.vcf.
        "scan_depth_pass": {
            "max_cov": int(meta["max_cov"]),
            "min_cov": int(meta["min_cov"]),
            "samtools_version": meta["samtools_version"],
        },
        "self_check": self_check(df, sm.input.vcf, sm.input.variants),
        "unit": "reads",
    }
    qc_io.write_json(sm.output.check, record)
    sc = record["self_check"]
    with open(sm.log[0], "w") as log:
        log.write(f"{len(df)} rows; {record['n_records_not_testable']} records not testable; "
                  f"self-check equal {sc['equal']}, expected {sc['n_records_expected']}, "
                  f"found {sc['n_records_found']}\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821 (Snakemake's script: directive defines it)
