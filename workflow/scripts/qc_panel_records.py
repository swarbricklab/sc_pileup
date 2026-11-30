"""Panel records and panel samples of one capture (rule qc_panel_records).

Reads the three files qc_panel_axis wrote from the VCF the capture piles at
(workflow/scripts/qc_panel_axis.sh) and writes, under
<outs.qc>/<platform>/<capture_id>/:

  panel_records.pileup.tsv.gz  One row per record of the VCF, in file order,
                               keyed by panel_record_idx (the record's 1-based
                               row). What the VCF alone says about the record:
                               its type, repeats at its position and of its
                               allele, whether cellsnp-lite loads it and
                               vartrix scores it, and the class of its
                               genotypes.
  panel_samples.pileup.tsv     One row per sample column, keyed by
                               panel_sample_idx: the column name and its counts
                               of each kind of genotype and of filled DS and GP
                               values.
  panel.pileup.json            The record and sample counts, the three panel
                               digests with the bcftools version, the declared
                               INFO and FORMAT tags and the REF check.

Every column is defined in workflow/schemas/qc_columns.tsv. No genotype matrix
and no per-sample genotype column is written. genotype_class is derived from
the genotypes: where every sample shares one genotype it states that genotype
for each of them (with one sample, for that sample), and
private_panel_sample_idx names the one sample that differs from all the others.
A VCF column is a panel_sample, never a donor_id. REF and ALT are written in
upper case.

Memory: the record list is read once, in chunks. The allele columns are kept as
categoricals and the genotypes as an int8 matrix of codes, so no genotype is
held as a Python object, and every rule below is computed once per distinct
allele string and applied to all records through the codes.

Outside Snakemake:
  python qc_panel_records.py CAPTURE_ID RECORDS SAMPLES SUMMARY \\
      OUT_RECORDS OUT_SAMPLES OUT_JSON
"""

import csv
import re
import sys
import time

import numpy as np
import pandas as pd

import qc_io

CHUNK_ROWS = 500_000

# Genotype codes of one sample at one record. A called genotype is diploid with
# alleles 0 and 1 only: 0/0, 0/1 (or 1/0) and 1/1 in either phase give 0, 1, 2.
HOM_REF, HET, HOM_ALT, MISSING, HALF, OTHER = 0, 1, 2, 3, 4, 5
# genotype_class words, indexed by: 0 to 2 the one genotype every sample has,
# 3 polymorphic, 4 incomplete, 5 other_genotype.
CLASS_WORDS = ["all_hom_ref", "all_het", "all_hom_alt", "polymorphic", "incomplete",
               "other_genotype"]
TYPE_WORDS = ["multiallelic", "biallelic_snv", "mnv", "indel", "other"]
NO_GENOTYPES = "no_genotypes_in_panel"
ALLELE_COLUMNS = ["chrom", "pos", "ref", "alt"]


def gt_code(gt):
    """The code of one GT string. Every allele missing (".", "./.", ".|.") is
    MISSING; some but not all missing ("./1", "0/.") is HALF; a diploid call of
    alleles 0 and 1 is HOM_REF, HET or HOM_ALT; anything else (one or three
    alleles, an allele index of 2 or more) is OTHER."""
    alleles = re.split(r"[/|]", gt)
    n_missing = sum(a == "." for a in alleles)
    if n_missing == len(alleles):
        return MISSING
    if n_missing:
        return HALF
    if len(alleles) == 2 and all(a in ("0", "1") for a in alleles):
        return alleles.count("1")
    return OTHER


def read_summary(path):
    """{key: value} from qc_panel_axis.sh's key<TAB>value lines."""
    out = {}
    with open(path) as fh:
        for line in fh:
            key, _, value = line.rstrip("\n").partition("\t")
            out[key] = value
    return out


def read_samples(path):
    """[(name, n_ds_filled, n_gp_filled)] in column order."""
    rows = []
    with open(path) as fh:
        for line in fh:
            name, n_ds, n_gp = line.rstrip("\n").split("\t")
            rows.append((name, int(n_ds), int(n_gp)))
    return rows


def upper(cat):
    """A categorical of allele strings with its words in upper case. Two words
    that differ only in case become one category."""
    words, inverse = np.unique(np.asarray(cat.categories.astype(str).str.upper(), dtype=object),
                               return_inverse=True)
    codes = inverse.astype(np.int32)[cat.codes]
    return pd.Categorical.from_codes(codes, categories=pd.Index(words, dtype=object))


def read_records(path, n_samples, n_records):
    """The record list: CHROM, and REF and ALT in upper case, as categoricals,
    POS as int64, and the genotypes as an int8 matrix (records x samples) of
    codes."""
    gt_names = ["gt" + str(j) for j in range(n_samples)]
    if not n_records:
        empty = pd.Categorical([], categories=pd.Index([], dtype=object))
        return empty, np.zeros(0, np.int64), empty, empty, np.zeros((0, n_samples), np.int8)
    dtype = {"chrom": "category", "pos": "int64", "ref": "category", "alt": "category"}
    dtype.update({g: "category" for g in gt_names})
    parts = {c: [] for c in ("chrom", "pos", "ref", "alt", "gt")}
    reader = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=ALLELE_COLUMNS + gt_names,
        dtype=dtype,
        keep_default_na=False,
        na_filter=False,
        quoting=csv.QUOTE_NONE,
        engine="c",
        chunksize=CHUNK_ROWS,
    )
    with reader:
        for chunk in reader:
            for c in ("chrom", "ref", "alt"):
                parts[c].append(chunk[c])
            parts["pos"].append(chunk["pos"].to_numpy())
            g = np.empty((len(chunk), n_samples), dtype=np.int8)
            for j, name in enumerate(gt_names):
                col = chunk[name]
                lut = np.array([gt_code(v) for v in col.cat.categories], dtype=np.int8)
                g[:, j] = lut[col.cat.codes.to_numpy()]
            parts["gt"].append(g)
    union = pd.api.types.union_categoricals
    return (
        union(parts["chrom"]),
        np.concatenate(parts["pos"]),
        upper(union(parts["ref"])),
        upper(union(parts["alt"])),
        np.concatenate(parts["gt"]),
    )


def per_value(cat, rule):
    """rule(Series of the distinct strings) for each record, through the codes:
    each distinct allele string is tested once."""
    values = pd.Series(cat.categories.astype(str))
    return np.asarray(rule(values))[cat.codes]


def class_records(chrom, pos, ref, alt):
    """The columns of a record that come from its four allele columns (REF and
    ALT already in upper case)."""
    n = len(pos)
    ref_len = per_value(ref, lambda v: v.str.len())
    alt_len = per_value(alt, lambda v: v.str.len())
    multi = per_value(alt, lambda v: v.str.contains(",", regex=False))
    # The classes of check_site_types.sh, first match wins.
    snv = per_value(ref, lambda v: v.str.fullmatch("[ACGT]")) & per_value(
        alt, lambda v: v.str.fullmatch("[ACGT]")
    )
    bases = per_value(ref, lambda v: v.str.fullmatch("[ACGTN]+")) & per_value(
        alt, lambda v: v.str.fullmatch("[ACGTN]+")
    )
    type_code = np.select([multi, snv, bases & (ref_len == alt_len), bases], [0, 1, 2, 3], 4)
    # Records at a position, and records of an allele. An allele written twice
    # shares a position, so only those positions are grouped.
    chrom_code = chrom.codes.astype(np.int64)
    pos_key = (chrom_code << 32) | pos  # POS is below 2**31
    if n:
        _, inverse, counts = np.unique(pos_key, return_inverse=True, return_counts=True)
        n_same_pos = counts[inverse]
    else:
        n_same_pos = np.zeros(0, np.int64)
    n_same_allele = np.ones(n, dtype=np.int64)
    at = np.flatnonzero(n_same_pos > 1)
    if len(at):
        sub = pd.DataFrame({"k": pos_key[at], "r": ref.codes[at], "a": alt.codes[at]})
        n_same_allele[at] = sub.groupby(["k", "r", "a"], sort=False)["k"].transform("size")
    return {
        "record_type": pd.Categorical.from_codes(type_code, categories=TYPE_WORDS),
        "is_multiallelic": multi,
        "n_records_same_pos": n_same_pos,
        "is_multirecord_pos": n_same_pos > 1,
        "n_records_same_allele": n_same_allele,
        # cellsnp-lite 1.2.2 (src/snp.c, get_snplist_from_vcf) skips a record
        # whose REF has more than one base, that has more than one ALT, or
        # whose one ALT has more than one base. ALT "." (no ALT) is loaded.
        "cellsnp_loadable": (ref_len == 1) & ~multi & (alt_len == 1),
        # vartrix 1.1.22 (src/main.rs, evaluate_rec) ignores a record with more
        # than one ALT, and one whose ALT haplotype holds a character outside
        # --valid-chars (default ATGCatgc, which the module keeps). ALT "."
        # adds nothing to the haplotype. Its reference flanks are not read here.
        "vartrix_scorable": ~multi & per_value(alt, lambda v: v.str.fullmatch("[ACGT]+") | (v == ".")),
        # The covered-variant scan (covered_variants.sh) tests depth positions
        # POS-1 .. POS+len(REF)-2, those from 1 on.
        "n_scan_pos": np.maximum(pos + ref_len - 2 - np.maximum(pos - 1, 1) + 1, 0),
    }


def class_genotypes(g):
    """The genotype columns of each record, and the count of each code per
    sample (6 x samples)."""
    n, k = g.shape
    if k == 0:
        empty = pd.array([pd.NA] * n, dtype="Int64")
        return {
            "n_samples_called": empty,
            "n_samples_missing": empty.copy(),
            "n_samples_other": empty.copy(),
            "genotype_class": pd.Categorical.from_codes(np.zeros(n, np.int8), categories=[""]),
            "private_panel_sample_idx": empty.copy(),
            "genotype_status": pd.Categorical.from_codes(np.zeros(n, np.int8), categories=[NO_GENOTYPES]),
        }, np.zeros((6, 0), np.int64)
    counts = np.stack([(g == v).sum(axis=0) for v in range(6)])
    n_called = (g <= HOM_ALT).sum(axis=1)
    n_missing = (g == MISSING).sum(axis=1) + (g == HALF).sum(axis=1)
    n_other = (g == OTHER).sum(axis=1)
    same = (g == g[:, :1]).all(axis=1)
    cls = np.where(n_missing > 0, 4, np.where(n_other > 0, 5, np.where(same, g[:, 0], 3)))
    # A private sample: three or more samples, all called, and all but one of
    # them with one genotype.
    private = pd.array(np.zeros(n, dtype=np.int64), dtype="Int64")
    if k >= 3:
        by_value = np.stack([(g == v).sum(axis=1) for v in (HOM_REF, HET, HOM_ALT)], axis=1)
        has = (n_called == k) & (by_value.max(axis=1) == k - 1)
        lone = np.argmax(by_value == 1, axis=1)
        sample = np.argmax(g == lone[:, None], axis=1) + 1
        private = pd.array(np.where(has, sample, 0), dtype="Int64")
    private[private == 0] = pd.NA
    return {
        "n_samples_called": n_called,
        "n_samples_missing": n_missing,
        "n_samples_other": n_other,
        "genotype_class": pd.Categorical.from_codes(cls, categories=CLASS_WORDS),
        "private_panel_sample_idx": private,
        "genotype_status": pd.Categorical.from_codes(np.zeros(n, np.int8), categories=[""]),
    }, counts


def main(capture_id, records, samples, summary, out_records, out_samples, out_json, log):
    t0 = time.time()

    def note(text):
        print(text + " (" + str(round(time.time() - t0, 1)) + " s)", file=log, flush=True)

    s = read_summary(summary)
    n_records, n_samples = int(s["n_records"]), int(s["n_samples"])
    sample_rows = read_samples(samples)
    if len(sample_rows) != n_samples:
        raise ValueError(samples + ": " + str(len(sample_rows)) + " samples, the summary says " + str(n_samples))
    chrom, pos, ref, alt, g = read_records(records, n_samples, n_records)
    if len(pos) != n_records:
        raise ValueError(records + ": " + str(len(pos)) + " records, the summary says " + str(n_records))
    note("read " + str(n_records) + " records of " + str(n_samples) + " sample column(s)")

    columns = {
        "capture_id": pd.Categorical.from_codes(np.zeros(n_records, np.int8), categories=[capture_id]),
        "panel_record_idx": np.arange(1, n_records + 1),
        "chrom": chrom,
        "pos": pos,
        "ref": ref,
        "alt": alt,
    }
    columns.update(class_records(chrom, pos, ref, alt))
    columns["n_samples"] = np.full(n_records, n_samples)
    genotype_columns, per_sample = class_genotypes(g)
    del g
    columns.update(genotype_columns)
    table = pd.DataFrame(columns, copy=False)  # the arrays are used nowhere else
    del columns
    note("classed the records")
    qc_io.write_table(table, out_records)
    note("wrote " + str(len(table)) + " rows to " + str(out_records))
    del table

    qc_io.write_table(
        pd.DataFrame(
            {
                "capture_id": [capture_id] * n_samples,
                "panel_sample_idx": list(range(1, n_samples + 1)),
                "panel_sample": [r[0] for r in sample_rows],
                "n_gt_hom_ref": per_sample[HOM_REF].tolist(),
                "n_gt_het": per_sample[HET].tolist(),
                "n_gt_hom_alt": per_sample[HOM_ALT].tolist(),
                "n_gt_missing": per_sample[MISSING].tolist(),
                "n_gt_half": per_sample[HALF].tolist(),
                "n_gt_other": per_sample[OTHER].tolist(),
                "n_ds_filled": [r[1] for r in sample_rows],
                "n_gp_filled": [r[2] for r in sample_rows],
            },
            dtype=object,
        ),
        out_samples,
    )

    mismatch = s["n_records_ref_mismatch"]
    qc_io.write_json(
        out_json,
        {
            "capture_id": capture_id,
            "n_records": n_records,
            "n_samples": n_samples,
            "site_axis_sha256": s["site_axis_sha256"],
            "panel_samples_sha256": s["panel_samples_sha256"],
            "panel_records_sha256": s["panel_records_sha256"],
            "bcftools_version": s["bcftools_version"],
            "genotype_status": "" if n_samples else NO_GENOTYPES,
            "info_tags": [t for t in s["info_tags"].split(",") if t],
            "format_tags": [t for t in s["format_tags"].split(",") if t],
            "ref_check_status": s["ref_check_status"],
            "n_records_ref_mismatch": int(mismatch) if mismatch else None,
        },
    )
    note("done")


if "snakemake" in globals():
    snakemake = snakemake  # noqa: F821  (injected by Snakemake)
    with open(snakemake.log[0], "w") as _log:
        main(
            snakemake.wildcards.capture_id,
            snakemake.input.records,
            snakemake.input.samples,
            snakemake.input.summary,
            snakemake.output.records,
            snakemake.output.samples,
            snakemake.output.panel,
            _log,
        )
elif __name__ == "__main__":
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    main(*sys.argv[1:8], log=sys.stderr)
