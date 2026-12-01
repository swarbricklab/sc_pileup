#!/usr/bin/env python3
"""Small, data-free unit tests for sc_pileup rules.

Each test builds tiny synthetic fixtures (from the text files in data/) in a
scratch directory, writes a config, and runs Snakemake on specific targets with
the tools on PATH (no containers). Needs: snakemake 7.32, bcftools, samtools,
htslib (htsfile, bgzip), cellsnp-lite, pandas, pyyaml. bedtools is optional:
without it the old-pipe comparison of the covered-variant scan is skipped.

Usage (from the repo root):
    python .tests/unit/test_workflow.py               # all tests
    python .tests/unit/test_workflow.py somatic       # tests whose name matches
    python .tests/unit/test_workflow.py --heavy-rules # heavy_rules.tsv's rows as
                                                      # the source gives them now
"""
import base64
import copy
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import tokenize
import traceback
from pathlib import Path

import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
BASE_CONFIG = yaml.safe_load((HERE / "config.yaml").read_text())
HEAVY_RULES_TSV = HERE / "heavy_rules.tsv"
SCRIPTS = REPO / "workflow" / "scripts"

# The QC modules, imported by name as a QC script imports them (Snakemake puts
# the script's folder on sys.path), and the table check beside this file.
sys.path[:0] = [str(SCRIPTS), str(HERE)]
import check_qc_tables  # noqa: E402
import qc_io  # noqa: E402
import qc_schema  # noqa: E402


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, text=True,
                          capture_output=True, **kw)


def deep_update(d, u):
    for k, v in u.items():
        if isinstance(v, dict) and isinstance(d.get(k), dict):
            deep_update(d[k], v)
        else:
            d[k] = v
    return d


class Workdir:
    """A scratch dir holding fixtures, a captures.csv and a config."""

    def __init__(self, tmp: Path):
        self.root = tmp
        self.out = tmp / "out"
        self.logs = tmp / "logs"

    def path(self, name):
        return self.root / name

    def bgzip_vcf(self, src: Path, name: str) -> Path:
        dst = self.path(name)
        sh(f"bcftools view --no-version -Oz -o {dst} {src} && bcftools index -f {dst}")
        return dst

    def write_captures(self, rows, columns):
        p = self.path("captures.csv")
        lines = [",".join(columns)] + [",".join(str(r.get(c, "")) for c in columns) for r in rows]
        p.write_text("\n".join(lines) + "\n")
        return p

    def write_config(self, overrides=None, sites=None):
        cfg = copy.deepcopy(BASE_CONFIG)
        cfg["deps"]["captures"] = str(self.path("captures.csv"))
        cfg["deps"]["sites_vcf"] = str(sites or self.path("sites.vcf.gz"))
        cfg["outs"]["root"] = str(self.out)
        cfg["outs"]["logs"] = str(self.logs)
        cfg["ref"]["souporcell"]["genome_fasta"] = str(self.path("genome.fa"))
        deep_update(cfg, overrides or {})
        p = self.path("config.yaml")
        p.write_text(yaml.safe_dump(cfg, sort_keys=False))
        return p

    def profile(self):
        """The repo's workflow profile (set-resources etc.), minus its conda
        settings: the rules have no conda envs and the tools are on PATH, and
        use-conda makes snakemake call `conda info`, absent on CI runners."""
        d = self.path("profile")
        if not d.exists():
            prof = yaml.safe_load((REPO / "profiles/workflow/config.yaml").read_text())
            for k in ("use-conda", "conda-frontend"):
                prof.pop(k, None)
            d.mkdir()
            (d / "config.yaml").write_text(yaml.safe_dump(prof, sort_keys=False))
        return d

    def snakemake(self, targets=(), dry=False, check=True, extra=(), env=None):
        cmd = [
            "snakemake", "--snakefile", str(REPO / "workflow/Snakefile"),
            "--configfile", str(self.path("config.yaml")),
            "--workflow-profile", str(self.profile()), "--retries", "0",
            "--directory", str(self.root), "--cores", "1",
            "--printshellcmds", "--nolock",
        ]
        if dry:
            cmd.append("-n")
        cmd += list(extra)
        cmd += [str(t) for t in targets]
        res = subprocess.run(cmd, text=True, capture_output=True, env=env)
        if check and res.returncode != 0:
            raise AssertionError("snakemake failed:\n" + res.stdout + res.stderr)
        return res


class Skip(Exception):
    """Raised by a test that cannot run here (a tool is missing)."""


def read_tsv(path):
    import pandas as pd
    return pd.read_csv(path, sep="\t", dtype=str)


def vcf_ids(path):
    with gzip.open(path, "rt") as fh:
        return [ln.split("\t")[2] for ln in fh if not ln.startswith("#")]


# --------------------------------------------------------------------------- #
# A finished tree of all three engines (fake_pileup), and the guard that keeps a
# later change from running a pileup again on a finished capture
# --------------------------------------------------------------------------- #
# A tiny panel with sample columns, and the outputs of all three engines and of
# the empty-droplet selection for it, so a collector can be tested without
# vartrix or popscle (CI has neither). One capture, `cap1`, platform `short`.
#
# panel_record_idx is the 1-based position of a record in FAKE_PANEL. The
# sample names are digits with a leading zero, so a reader that turns an id
# into a number loses them.
FAKE_SAMPLES = ["0101", "0102", "0103"]
FAKE_CONTIGS = {"chr1": 1000, "chr2": 1000}
FAKE_PANEL = [  # (ID, CHROM, POS, REF, ALT, genotypes of FAKE_SAMPLES)
    ("poly", "chr1", 100, "A", "G", ["0/0", "0/1", "1/1"]),       # 1 polymorphic
    ("pos_g", "chr1", 200, "C", "G", ["0/1", "0/0", "0/0"]),      # 2 a position with
    ("pos_t", "chr1", 200, "C", "T", ["0/0", "0/1", "0/0"]),      # 3   two records
    ("multi", "chr1", 300, "G", "A,T", ["0/1", "0/2", "1/2"]),    # 4 two ALT
    ("twin_a", "chr1", 400, "T", "C", ["0/1", "0/0", "0/0"]),     # 5 one allele written
    ("twin_b", "chr1", 400, "T", "C", ["0/0", "0/1", "0/0"]),     # 6   twice, other GTs
    ("hom_ref", "chr1", 500, "A", "C", ["0/0", "0/0", "0/0"]),    # 7 all 0/0
    ("het", "chr2", 100, "G", "A", ["0/1", "0/1", "0/1"]),        # 8 all 0/1
    ("hom_alt", "chr2", 200, "C", "T", ["1/1", "1/1", "1/1"]),    # 9 all 1/1
    ("missing", "chr2", 300, "A", "G", ["0/1", "./.", "0/0"]),    # 10 a missing GT
    ("oth_only", "chr2", 400, "T", "A", ["0/0", "0/1", "0/0"]),   # 11 other bases only
    ("del", "chr2", 500, "GAT", "G", ["0/1", "0/0", "0/0"]),      # 12 a deletion
]
# The cell barcodes in the capture's list (barcodes.tsv.gz), in its order. The
# engines' column orders differ as on real outputs: cellsnp and popscle sort the
# barcodes, souporcell keeps this order.
FAKE_CELLS = ["CCCC-1", "AAAA-1", "TTTT-1", "GGGG-1"]
# Molecules (REF, ALT, other-base UMIs) per (panel_record_idx, barcode), the same
# for every engine that stores the record. A molecule at a position counts at
# every record there: the G read at chr1:200 is ALT for record 2 and other for
# record 3, and the twin records 5 and 6 count the same molecule.
FAKE_UMIS = {
    (1, "AAAA-1"): (1, 0, 0), (1, "CCCC-1"): (0, 2, 0), (1, "GGGG-1"): (1, 1, 0),
    (2, "AAAA-1"): (0, 1, 0), (2, "CCCC-1"): (1, 0, 0),
    (3, "AAAA-1"): (0, 0, 1), (3, "CCCC-1"): (1, 0, 0),
    (5, "TTTT-1"): (0, 1, 0), (6, "TTTT-1"): (0, 1, 0),
    (7, "AAAA-1"): (2, 0, 0), (7, "GGGG-1"): (0, 1, 0),
    (8, "AAAA-1"): (1, 1, 0), (8, "TTTT-1"): (0, 1, 0),
    (9, "CCCC-1"): (0, 1, 0), (9, "GGGG-1"): (1, 0, 0), (9, "TTTT-1"): (0, 0, 1),
    (10, "TTTT-1"): (1, 0, 0),
    (11, "AAAA-1"): (0, 0, 1),
    (12, "AAAA-1"): (0, 0, 1), (12, "CCCC-1"): (1, 0, 0),
}
# The records each engine stores, in its row order.
#  cellsnp: records with one REF base and one ALT base and a molecule; record
#    11 is a row with other-base counts only (DP 0).
#  souporcell (variants.vcf, the scan's output): records 10 and 11 fall outside
#    the depth range; the deletion is written twice (two in-range runs among
#    its tested positions); the two-ALT record has a row and no entry, since
#    vartrix skips multi-allelic records. An entry with REF 0 and ALT 0 (other
#    bases only) is a vartrix zero line: four of them (records 3 and 9, and
#    the deletion's two rows).
#  popscle (pileup.var.gz): neither the two-ALT record nor the deletion.
FAKE_CELLSNP_RECORDS = [1, 2, 3, 5, 6, 7, 8, 9, 10, 11]
FAKE_SCAN_RECORDS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 12]
FAKE_POPSCLE_RECORDS = [1, 2, 3, 5, 6, 7, 8, 9, 10, 11]
# Empty droplets: the barcodes of the unit raw matrix (data/raw_matrix) outside
# FAKE_CELLS whose UMI total is in FAKE_UMI_WINDOW, and their molecules.
# FAKE_UMI_WINDOW is select_empty_barcodes' own default. FAKE_CONFIG gives
# params.empties without umi_window, so a default added in the schema for it
# reaches the job, as it would with a consumer's config that leaves it out (the
# schema fills a default only inside a block the config has).
FAKE_UMI_WINDOW = [10, 100]
FAKE_EMPTY_UMIS = {(1, "ACAC-1"): (1, 0, 0), (7, "CACA-1"): (0, 1, 0),
                   (8, "ATAT-1"): (0, 0, 1)}
FAKE_EMPTY_RECORDS = [1, 7, 8]
# The panel is given relative to the working folder, as a consumer's config
# gives it (Snakemake runs with --directory w.root).
FAKE_CONFIG = {
    "deps": {"sites_vcf": "sites.vcf.gz"},
    "engines": ["cellsnp", "popscle", "souporcell"],
    "barcode_sets": ["cells", "empties"],
    "qc": True,
    "params": {"empties": {}, "souporcell": {"min_cov": 2}},
}


def write_fake_config(w, overrides=None):
    """w's config: the unit base config, FAKE_CONFIG, then `overrides`."""
    return w.write_config(deep_update(copy.deepcopy(FAKE_CONFIG), overrides or {}))


def _gz(path, text):
    """gzip with mtime 0 and no name in the header, as the module writes."""
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb",
                                                 fileobj=raw, mtime=0) as gz:
        gz.write(text.encode())


def _bgzip(path, text):
    """BGZF, as cellSNP-lite writes its base VCF (htslib's bgzip)."""
    with open(path, "wb") as fh:
        subprocess.run(["bgzip", "-c"], input=text.encode(), stdout=fh, check=True)


def _vcf_line(rec):
    rid, chrom, pos, ref, alt, gts = FAKE_PANEL[rec - 1]
    return "\t".join([chrom, str(pos), rid, ref, alt, ".", "PASS", ".", "GT"] + gts)


def _vcf_header():
    return ("##fileformat=VCFv4.2\n"
            + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in FAKE_CONTIGS.items())
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                         "INFO", "FORMAT"] + FAKE_SAMPLES) + "\n")


def _mtx_text(field, n_rows, n_cols, entries, sep, comment):
    lines = [f"%%MatrixMarket matrix coordinate {field} general", comment,
             sep.join(str(x) for x in (n_rows, n_cols, len(entries)))]
    lines += [sep.join(str(x) for x in e) for e in entries]
    return "\n".join(lines) + "\n"


def _mtx_read(path):
    """(n_rows, n_cols, [(row, col, value)]) of a small MatrixMarket file."""
    lines = [ln for ln in Path(path).read_text().splitlines() if not ln.startswith("%")]
    n_rows, n_cols, _ = (int(x) for x in lines[0].split())
    return n_rows, n_cols, [tuple(int(float(x)) for x in ln.split()) for ln in lines[1:]]


def _fake_cellsnp(d, records, barcodes, umis):
    """cellSNP-lite's five files: rows are `records`, columns sorted barcodes."""
    d.mkdir(parents=True, exist_ok=True)
    cols = sorted(barcodes)
    ad, dp, oth, base = [], [], [], []
    for r, rec in enumerate(records, 1):
        n_ad = n_dp = n_oth = 0
        for c, bc in enumerate(cols, 1):
            ref, alt, other = umis.get((rec, bc), (0, 0, 0))
            if ref + alt:
                dp.append((r, c, ref + alt))
            if alt:
                ad.append((r, c, alt))
            if other:
                oth.append((r, c, other))
            n_ad, n_dp, n_oth = n_ad + alt, n_dp + ref + alt, n_oth + other
        _, chrom, pos, ref_b, alt_b, _ = FAKE_PANEL[rec - 1]
        base.append(f"{chrom}\t{pos}\t.\t{ref_b}\t{alt_b}\t.\tPASS\t"
                    f"AD={n_ad};DP={n_dp};OTH={n_oth}\n")
    _bgzip(d / "cellSNP.base.vcf.gz", "##fileformat=VCFv4.2\n"
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(base))
    (d / "cellSNP.samples.tsv").write_text("".join(b + "\n" for b in cols))
    for name, entries in [("AD", ad), ("DP", dp), ("OTH", oth)]:
        (d / f"cellSNP.tag.{name}.mtx").write_text(
            _mtx_text("integer", len(records), len(cols), entries, "\t", "%"))


def _fake_souporcell(d):
    """vartrix's matrices with their barcodes and variants.vcf."""
    d.mkdir(parents=True, exist_ok=True)
    entries = []
    for r, rec in enumerate(FAKE_SCAN_RECORDS, 1):
        if "," in FAKE_PANEL[rec - 1][4]:
            continue
        for c, bc in enumerate(FAKE_CELLS, 1):
            if (rec, bc) in FAKE_UMIS:
                ref, alt, _ = FAKE_UMIS[(rec, bc)]
                entries.append((r, c, ref, alt))
    for name, i in [("ref", 2), ("alt", 3)]:
        (d / f"{name}.mtx").write_text(_mtx_text(
            "real", len(FAKE_SCAN_RECORDS), len(FAKE_CELLS),
            [(e[0], e[1], e[i]) for e in entries], " ", "% written by sprs"))
    (d / "barcodes.tsv").write_text("".join(b + "\n" for b in FAKE_CELLS))
    (d / "variants.vcf").write_text(
        _vcf_header() + "".join(_vcf_line(rec) + "\n" for rec in FAKE_SCAN_RECORDS))


def _fake_popscle(d):
    """dsc-pileup's merged files, shaped like the module's: droplets numbered from
    0 in barcode order, SNP ids from 0 in panel order, the headers and column
    counts of the real files. Made up, since no test reads them yet: the row
    order of pileup.plp.gz (by SNP, then droplet; the real file keeps popscle's
    own order), its allele codes (0 REF, 1 ALT, 2 other) and base qualities,
    NUM.READ and NUM.UMI in pileup.cel.gz, and every column of pileup.umi.gz
    after the droplet id."""
    d.mkdir(parents=True, exist_ok=True)
    droplets = sorted(FAKE_CELLS)
    var, plp, umi = [], [], []
    per_droplet = {bc: [0, 0] for bc in droplets}  # UMIs at SNPs, SNPs
    for s, rec in enumerate(FAKE_POPSCLE_RECORDS):
        _, chrom, pos, ref, alt, gts = FAKE_PANEL[rec - 1]
        alleles = [a for g in gts for a in g.split("/") if a != "."]
        var.append(f"{s}\t{chrom}\t{pos}\t{ref}\t{alt}\t"
                   f"{alleles.count('1') / len(alleles):.5f}\n")
        for i, bc in enumerate(droplets):
            if (rec, bc) not in FAKE_UMIS:
                continue
            n_ref, n_alt, n_oth = FAKE_UMIS[(rec, bc)]
            codes = "0" * n_ref + "1" * n_alt + "2" * n_oth
            plp.append(f"{i}\t{s}\t{codes}\t{'F' * len(codes)}\n")
            for k in range(len(codes)):
                umi.append(f"{i}\tU{s:03d}{k:03d}\t1\t0\t{chrom}:{pos}:1:+\n")
            per_droplet[bc][0] += len(codes)
            per_droplet[bc][1] += 1
    cel = [f"{i}\t{bc}\t{per_droplet[bc][0] + 15}\t{per_droplet[bc][0] + 10}\t"
           f"{per_droplet[bc][0]}\t{per_droplet[bc][1]}\n" for i, bc in enumerate(droplets)]
    _gz(d / "pileup.cel.gz", "#DROPLET_ID\tBARCODE\tNUM.READ\tNUM.UMI\tNUM.UMIwSNP\t"
        "NUM.SNP\n" + "".join(cel))
    _gz(d / "pileup.var.gz", "#SNP_ID\tCHROM\tPOS\tREF\tALT\tAF\n" + "".join(var))
    _gz(d / "pileup.plp.gz", "#DROPLET_ID\tSNP_ID\tALLELES\tBASEQS\n" + "".join(plp))
    _gz(d / "pileup.umi.gz", "".join(umi))


def _fake_selection(d, raw_totals):
    """select_empty_barcodes' two files, as the script would write them."""
    import numpy as np
    import pandas as pd
    lo, hi = FAKE_UMI_WINDOW
    in_window = {b: n for b, n in raw_totals.items() if lo <= n <= hi}
    selected = sorted(b for b in in_window if b not in FAKE_CELLS)
    assert selected == sorted({b for _, b in FAKE_EMPTY_UMIS}), selected
    umis = np.array([raw_totals[b] for b in selected])
    q = np.quantile(umis, [0.05, 0.25, 0.5, 0.75, 0.95])
    d.mkdir(parents=True, exist_ok=True)
    _gz(d / "barcodes.tsv.gz", "".join(b + "\n" for b in selected))
    summary = pd.DataFrame([{
        "capture_id": "cap1", "umi_window_min": lo, "umi_window_max": hi,
        "n_raw_barcodes": len(raw_totals), "n_cell_barcodes": len(FAKE_CELLS),
        "n_cell_barcodes_in_window": sum(b in FAKE_CELLS for b in in_window),
        "n_selected": len(selected), "total_umis_selected": int(umis.sum()),
        "umi_q05": q[0], "umi_q25": q[1], "umi_median": q[2], "umi_q75": q[3],
        "umi_q95": q[4]}])
    for c in ["umi_q05", "umi_q25", "umi_median", "umi_q75", "umi_q95"]:
        summary[c] = summary[c].round(3)
    summary.to_csv(d / "summary.csv", index=False, lineterminator="\n")


def _fake_genome(w):
    """chr1 and chr2 with the panel's REF bases in place, and a .fai."""
    seqs = {c: list(("ACGT" * n)[:n]) for c, n in FAKE_CONTIGS.items()}
    for _, chrom, pos, ref, _, _ in FAKE_PANEL:
        seqs[chrom][pos - 1:pos - 1 + len(ref)] = list(ref)
    fasta, fai, offset = "", "", 0
    for chrom, seq in seqs.items():
        head = ">" + chrom + "\n"
        body = "".join("".join(seq[i:i + 60]) + "\n" for i in range(0, len(seq), 60))
        fai += f"{chrom}\t{len(seq)}\t{offset + len(head)}\t60\t61\n"
        fasta += head + body
        offset += len(head) + len(body)
    w.path("genome.fa").write_text(fasta)
    w.path("genome.fa.fai").write_text(fai)


FAKE_CAPTURE_COLUMNS = ["capture_id", "platform", "bam", "barcodes", "raw_matrix"]
# Inputs that a DVC checkout leaves as links into its cache, outside the results.
FAKE_LINKED_INPUTS = ["pileup.bam", "pileup.bam.bai", "sites.vcf.gz", "sites.vcf.gz.csi",
                      "barcodes.tsv.gz"]
# The log files a finished run of FAKE_CONFIG keeps beside the engine outputs,
# per rule, with {chrom} for each of popscle's chromosomes. Their content is made
# up and says so; no rule reads them yet.
FAKE_LOGS = {
    "cellsnp_pileup": "cellsnp/short/cap1.log",
    "cellsnp_pileup_empties": "empties/cellsnp/short/cap1.log",
    "select_empty_barcodes": "empties/selection/cap1.log",
    "souporcell_covered_variants": "souporcell/short/cap1/covered_variants.log",
    "souporcell_vartrix": "souporcell/short/cap1/vartrix.log",
    "split_bam_by_chromosome": "popscle/short/cap1/split_bam_{chrom}.log",
    "split_vcf_by_chromosome": "popscle/short/cap1/split_vcf_{chrom}.log",
    "dsc_pileup_by_chromosome": "popscle/short/cap1/dsc_pileup_{chrom}.log",
    "wrangle_plp_by_chromosome": "popscle/short/cap1/wrangle_plp_{chrom}.log",
    "wrangle_umi_by_chromosome": "popscle/short/cap1/wrangle_umi_{chrom}.log",
    "merge_cel": "popscle/short/cap1/merge_cel.log",
    "merge_var": "popscle/short/cap1/merge_var.log",
    "merge_plp": "popscle/short/cap1/merge_plp.log",
    "merge_umi": "popscle/short/cap1/merge_umi.log",
}
FAKE_POPSCLE_CHROMS = ["chr" + str(i) for i in range(1, 23)]  # popscle.smk's list


def fake_capture(w, capture_id="cap1", platform="short"):
    """A captures.csv row for the fabricated inputs, with paths relative to
    w.root (Snakemake runs there), as a consumer's sheet gives them."""
    return dict(capture_id=capture_id, platform=platform, bam="pileup.bam",
                barcodes="barcodes.tsv.gz", raw_matrix="raw_feature_bc_matrix")


def _link_into_cache(w, names):
    """Move each file into w/cache/<md5[:2]>/<md5[2:]>, named by its content as
    DVC names an object, and leave a symbolic link in its place."""
    for name in names:
        p = w.path(name)
        md5 = hashlib.md5(p.read_bytes()).hexdigest()
        obj = w.path("cache") / md5[:2] / md5[2:]
        obj.parent.mkdir(parents=True, exist_ok=True)
        p.rename(obj)
        p.symlink_to(obj)


def fake_pileup(w, overrides=None):
    """A finished tree for one capture (cap1, short): the inputs (panel VCF,
    header-only BAM, barcode list, raw matrix, genome), the kept outputs of
    every engine and of the empty-droplet selection, with no temp() file, and
    the engines' log files, as a finished run leaves them. The sheet and the
    config give the inputs relative to w.root, and the BAM, the panel and the
    barcode list are links into a cache folder outside the results, as a DVC
    checkout leaves them. The config is FAKE_CONFIG plus `overrides`. File
    times are ordered as a run leaves them (inputs, then the selection and the
    remapped BAM, then the engine outputs), so a dry run plans only rules whose
    outputs are absent. Needs bcftools, samtools and bgzip. Returns the folders."""
    raw = w.path("raw_feature_bc_matrix")
    raw.mkdir()
    for f in ["matrix.mtx", "barcodes.tsv", "features.tsv"]:
        sh(f"gzip -c {DATA / 'raw_matrix' / f} > {raw / (f + '.gz')}")
    raw_totals = dict(RAW_GEX_TOTALS)
    src = w.path("panel.vcf")
    src.write_text(_vcf_header() + "".join(_vcf_line(i) + "\n"
                                           for i in range(1, len(FAKE_PANEL) + 1)))
    w.bgzip_vcf(src, "sites.vcf.gz")
    w.path("header.sam").write_text(
        "@HD\tVN:1.6\tSO:coordinate\n"
        + "".join(f"@SQ\tSN:{c}\tLN:{n}\n" for c, n in FAKE_CONTIGS.items()))
    sh(f"samtools view -b -o {w.path('pileup.bam')} {w.path('header.sam')}"
       f" && samtools index {w.path('pileup.bam')}")
    _gz(w.path("barcodes.tsv.gz"), "".join(b + "\n" for b in FAKE_CELLS))
    _link_into_cache(w, FAKE_LINKED_INPUTS)
    _fake_genome(w)
    w.write_captures([fake_capture(w)], FAKE_CAPTURE_COLUMNS)
    write_fake_config(w, overrides)
    inputs = list(w.root.rglob("*"))  # files and folders (raw_matrix is a folder)

    dirs = {
        "cellsnp": w.out / "cellsnp/short/cap1",
        "souporcell": w.out / "souporcell/short/cap1",
        "popscle": w.out / "popscle/short/cap1",
        "empties_cellsnp": w.out / "empties/cellsnp/short/cap1",
        "empties_selection": w.out / "empties/selection/cap1",
    }
    _fake_selection(dirs["empties_selection"], raw_totals)
    remap = dirs["souporcell"] / "remap"
    remap.mkdir(parents=True)
    shutil.copy(w.path("pileup.bam"), remap / "minimap_tagged_sorted.bam")
    shutil.copy(w.path("pileup.bam.bai"), remap / "minimap_tagged_sorted.bam.bai")
    middle = [p for p in dirs["empties_selection"].iterdir()] + list(remap.iterdir())
    _fake_cellsnp(dirs["cellsnp"], FAKE_CELLSNP_RECORDS, FAKE_CELLS, FAKE_UMIS)
    _fake_cellsnp(dirs["empties_cellsnp"], FAKE_EMPTY_RECORDS,
                  [b for _, b in FAKE_EMPTY_UMIS], FAKE_EMPTY_UMIS)
    _fake_souporcell(dirs["souporcell"])
    _fake_popscle(dirs["popscle"])
    for rule, log in FAKE_LOGS.items():
        for chrom in FAKE_POPSCLE_CHROMS if "{chrom}" in log else [None]:
            p = w.logs / log.replace("{chrom}", chrom or "")
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(f"made up by fake_pileup in the unit tests; not a log of {rule}\n")
    now = time.time()
    for p in list(w.out.rglob("*")) + list(w.logs.rglob("*")):
        if p.is_file():
            os.utime(p, (now - 1, now - 1))
    for p in middle:
        os.utime(p, (now - 2, now - 2))
    for p in inputs:
        os.utime(p, (now - 3600, now - 3600))
    return dirs


# The engines' logs, as the module's rules write them for fake_pileup's tree,
# with the lines a real run writes (cellsnp-lite 1.2.2, the covered-variant
# scan with samtools 1.22, popscle dsc-pileup) around the facts the run record
# reads. Logs are not outputs: a finished tree may hold them or not.
FAKE_LOG_CELLSNP = """[I::main] start time: 2026-01-01 00:00:00
[W::check_args] Max depth set to maximum value (2147483647)
[I::main] loading the VCF file for given SNPs ...
[I::main] fetching {n_records} candidate variants ...
[I::main] mode 1a: fetch given SNPs in {n_cells} single cells.
[I::csp_fetch_core][Thread-0] 100.00% SNPs processed.
[I::main] All Done!
[I::main] end time: 2026-01-01 00:00:01
[I::main] time spent: 1 seconds.
"""
FAKE_LOG_POPSCLE = """[cramore dsc-pileup] -- Produce pileup of dsc-RNAseq

Available Options

The following parameters are available. Ones with "[]" are in effect:
           Options for input SAM/BAM/CRAM : --sam [out/popscle/short/cap1/split/{chrom}.bam],
                                            --tag-group [CB], --tag-UMI [UB],
                                            --exclude-flag [1796]
                Options for input VCF/BCF : --vcf [out/popscle/short/cap1/split/{chrom}.vcf.gz],
                                            --sm, --sm-list
                           Output Options : --out [out/popscle/short/cap1/by_chrom/{chrom}],
                                            --sam-verbose [1000000],
                                            --vcf-verbose [10000], --skip-umi
   SNP-overlapping Read filtering Options : --cap-BQ [40], --min-BQ [13],
                                            --min-MQ [20], --min-TD,
                                            --excl-flag [3844]
           Cell/droplet filtering options : --group-list [barcodes.tsv.gz],
                                            --min-total, --min-uniq, --min-snp

Run with --help for more detailed help messages of each argument.

NOTICE [2026/01/01 00:00:00] - Finished loading 4 droplet/cell barcodes to consider
NOTICE [2026/01/01 00:00:00] - Finished reading {n_markers} markers from the VCF file
"""
FAKE_POPSCLE_OPTIONS = {"tag-group": "CB", "tag-UMI": "UB", "exclude-flag": "1796",
                        "sam-verbose": "1000000", "vcf-verbose": "10000", "cap-BQ": "40",
                        "min-BQ": "13", "min-MQ": "20", "excl-flag": "3844",
                        "group-list": "barcodes.tsv.gz"}


def fake_logs(w, capture="cap1", platform="short"):
    """The engines' logs of fake_pileup's tree under outs.logs of w's config:
    cellsnp (cells and empties), the scan and vartrix, and popscle's 22
    dsc-pileup logs. Returns {name: path}."""
    logs = Path(yaml.safe_load(w.path("config.yaml").read_text())["outs"]["logs"])
    logs = logs if logs.is_absolute() else w.root / logs
    by_chrom = {c: sum(1 for r in FAKE_POPSCLE_RECORDS if FAKE_PANEL[r - 1][1] == c)
                for c in ["chr" + str(i) for i in range(1, 23)]}
    n_loadable = sum(1 for _, _, _, ref, alt, _ in FAKE_PANEL
                     if len(ref) == 1 and len(alt) == 1)
    files = {
        "cellsnp": (logs / f"cellsnp/{platform}/{capture}.log",
                    FAKE_LOG_CELLSNP.format(n_records=n_loadable, n_cells=len(FAKE_CELLS))),
        "empties": (logs / f"empties/cellsnp/{platform}/{capture}.log",
                    FAKE_LOG_CELLSNP.format(n_records=n_loadable,
                                            n_cells=len(FAKE_EMPTY_UMIS))),
        "scan": (logs / f"souporcell/{platform}/{capture}/covered_variants.log",
                 "samtools 1.22\n"),
        "vartrix": (logs / f"souporcell/{platform}/{capture}/vartrix.log",
                    "[W::hts_idx_load3] The index file is older than the data file\n"),
    }
    for chrom, n in by_chrom.items():
        files["popscle_" + chrom] = (
            logs / f"popscle/{platform}/{capture}/dsc_pileup_{chrom}.log",
            FAKE_LOG_POPSCLE.format(chrom=chrom, n_markers=n))
    for path, text in files.values():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    return {k: v[0] for k, v in files.items()}


# --- The pileup rerun guard ------------------------------------------------------
# On a finished tree, Snakemake 7.32.4 plans a job again when another job needs
# one of its outputs that is missing, when an input or the script it runs is
# newer than its outputs, or, where it recorded the run, when its params, its
# set of input files, its code or its container image changed. A pileup job
# planned again re-piles the capture, and the popscle per-chromosome files are
# temporary, so a merge step planned again re-runs every dsc-pileup job. Three
# tests keep a change from doing that by accident:
#   a. on a fabricated finished tree, a dry run plans only QC_ALLOWED_RULES;
#   b. every rule outside QC_ALLOWED_RULES or in QC_COSTLY_RULES, by its text,
#      and every file under workflow/scripts/ or tools/ that such a rule runs or
#      reads, by its bytes, match their digests in heavy_rules.tsv, and each of
#      those rules has a row;
#   c. what Snakemake records of those rules' jobs on the fabricated tree, after
#      `snakemake --touch` under each config of GUARD_VARIANTS (each output's
#      params, input files, shell command and container image, with the bytes
#      of every repository file a job takes as an input), matches their digest
#      there as well. The params, input and container triggers compare these
#      records.
# What (a) cannot see: the fabricated outputs are newer than every checked-out
# file, so a script or input that a checkout makes newer than a consumer's
# outputs goes unseen, and the tree holds no Snakemake records, so the params,
# input-set, recorded-code and container triggers cannot fire on it. Both show
# only on a tree with real file times and Snakemake's own records, such as a
# fixture run at the base commit checked out at the change. (b) and (c) stand
# in for them by digest. (c) leaves out the recorded code, which is Python
# bytecode and differs between Python versions, and (b) digests the rules' text
# and their scripts in its place.
# (a) reads the "Job stats" table that Snakemake 7.32.4 prints and (c) the
# record files it writes under .snakemake/metadata/, so a Snakemake upgrade can
# change what both see, and the rows are then recorded again.
#
# Rules a dry run may plan on a finished tree: the target rule and the QC rules,
# which read kept files only. A new QC rule is added here. A QC rule that is
# off by default is not in the plan of FAKE_CONFIG, so the change that adds it
# also runs (a) with a config that switches it on.
QC_ALLOWED_RULES = {
    "all",  # the target rule: planned whenever another rule is
    "capture_metrics",
    "cohort_metrics",
    "collect_pileup_tables",
    "qc_panel_axis",
    "qc_panel_records",
    "souporcell_scan_depth",  # reads the BAM again; only with qc_scan_depth
    "souporcell_scan_depth_table",
    "qc_bam_header",
    "qc_run_record",
    "qc_row_map",
    "qc_row_map_empties",
    "qc_empties_selection",
}
# The QC rules among them that are costly to run again, such as one that reads
# the BAM: an edit to one, or to a file it runs or reads, would re-run it on
# every finished capture, which (a) allows. (b) and (c) digest them as they do
# the rules outside QC_ALLOWED_RULES, and GUARD_VARIANTS switches them on.
QC_COSTLY_RULES = {
    "souporcell_scan_depth",
}


def _digested(rule):
    """True for a rule that heavy_rules.tsv holds digests of: a rule outside
    QC_ALLOWED_RULES, or one of QC_COSTLY_RULES."""
    return rule not in QC_ALLOWED_RULES or rule in QC_COSTLY_RULES
HEAVY_ROW_ADVICE = (
    "Update a row only in a change that is meant to touch that rule, and say so in "
    "its pull request; print the rows as they are now with "
    "`python .tests/unit/test_workflow.py --heavy-rules`.")


def planned_rules(w, snakefile=None, targets=()):
    """({rule: jobs}, dry-run output) for a dry run in w with Snakemake's
    default rerun triggers."""
    cmd = ["snakemake", "--snakefile", str(snakefile or REPO / "workflow/Snakefile"),
           "--configfile", str(w.path("config.yaml")),
           "--workflow-profile", str(w.profile()), "--directory", str(w.root),
           "--cores", "1", "--nolock", "-n"] + [str(t) for t in targets]
    res = subprocess.run(cmd, text=True, capture_output=True)
    out = res.stdout + res.stderr
    assert res.returncode == 0, "dry run failed:\n" + out
    plan, in_table = {}, False
    for line in res.stdout.splitlines():
        if line.startswith("Job stats:"):
            in_table = True
        elif in_table and line.startswith("total"):
            break
        elif in_table:
            parts = line.split()
            if len(parts) == 2 and parts[1].isdigit():
                plan[parts[0]] = int(parts[1])
    return plan, out


def _patch(path, old, new):
    text = path.read_text()
    assert text.count(old) == 1, f"{path.name}: {old!r} found {text.count(old)} times"
    path.write_text(text.replace(old, new))


def _source_copy(w, name):
    """A copy of the repository's workflow/, tools/, config/ and workflow
    profile, file times kept, to patch. Returns the copy's root."""
    root = w.path(name)
    for d in ["workflow", "tools", "config", "profiles/workflow"]:
        shutil.copytree(REPO / d, root / d)
    return root


def test_finished_tree_plans_only_qc_rules(w):
    fake_pileup(w)
    # qc_scan_depth (off by default) adds QC rules that read the BAM and the
    # site VCF the scan reads, so it is tried on as well.
    for skip_remap, scan_depth in [(True, False), (False, False), (True, True), (False, True)]:
        write_fake_config(w, {"params": {"souporcell": {"skip_remap": skip_remap}},
                              "qc_scan_depth": scan_depth})
        plan, out = planned_rules(w)
        assert "capture_metrics" in plan, out  # the plan reached the tree
        assert ("souporcell_scan_depth" in plan) == scan_depth, out
        other = sorted(set(plan) - QC_ALLOWED_RULES)
        assert not other, (
            f"on a finished tree (skip_remap {skip_remap}, qc_scan_depth {scan_depth}) "
            "a dry run plans " + ", ".join(other) + ". A new output or input on a "
            "pileup rule re-runs it on every finished capture; a new QC rule goes in "
            "QC_ALLOWED_RULES.\n" + out)


# A rule that reads a new output of cellsnp_pileup, as a new QC rule would.
EXTRA_QC_RULE = """

rule qc_extra:
    input:
        out_dir / "cellsnp/{platform}/{capture_id}/extra.tsv",
    output:
        out_dir / "qc/{platform}/{capture_id}/extra.txt",
    shell:
        "cp {input} {output}"
"""


def test_finished_tree_guard_sees_new_output_and_input(w):
    # Negative controls: the guard above fails on each of these edits.
    fake_pileup(w)
    # A new output on a pileup rule, read by a new QC rule. (Snakemake 7.32
    # plans a rule for a missing output only when a job needs that output, and
    # a new output is added to be read.)
    wf = _source_copy(w, "new_output") / "workflow"
    _patch(wf / "rules/cellsnp.smk",
           '        oth=out_dir / "cellsnp/{platform}/{capture_id}/cellSNP.tag.OTH.mtx",\n',
           '        oth=out_dir / "cellsnp/{platform}/{capture_id}/cellSNP.tag.OTH.mtx",\n'
           '        extra=out_dir / "cellsnp/{platform}/{capture_id}/extra.tsv",\n')
    (wf / "rules/qc.smk").write_text((wf / "rules/qc.smk").read_text() + EXTRA_QC_RULE)
    plan, out = planned_rules(w, wf / "Snakefile",
                              targets=["all", w.out / "qc/short/cap1/extra.txt"])
    assert "cellsnp_pileup" in plan and "qc_extra" in plan, out
    # A new input, newer than the rule's outputs.
    wf = _source_copy(w, "new_input") / "workflow"
    newer = w.path("new_input.txt")
    newer.write_text("written after the tree\n")
    _patch(wf / "rules/souporcell.smk",
           '    output:\n        ref=out_dir / "souporcell/{platform}/{capture_id}/ref.mtx",\n',
           f'        extra="{newer}",\n'
           '    output:\n        ref=out_dir / "souporcell/{platform}/{capture_id}/ref.mtx",\n')
    plan, out = planned_rules(w, wf / "Snakefile")
    assert "souporcell_vartrix" in plan, out
    # A comment appended to a popscle merge script, with the script newer than
    # pileup.cel.gz, as a checkout leaves an edited file on a finished tree: the
    # per-chromosome files are temporary, so every dsc-pileup job is planned.
    # On the unchanged tree the checked-out script is older than the fabricated
    # outputs, which is why (a) alone cannot see such an edit and (b) digests it.
    wf = _source_copy(w, "merge_cel") / "workflow"
    script = wf / "scripts/merge_cel.py"
    script.write_text(script.read_text() + "# a comment\n")
    plan, out = planned_rules(w, wf / "Snakefile")
    assert plan.get("merge_cel") == 1 and plan.get("dsc_pileup_by_chromosome") == 22, out


# --- Digests of the rules outside QC_ALLOWED_RULES or in QC_COSTLY_RULES --------
_RULE_START = re.compile(r"^(?:rule|checkpoint)\s+(\w+)\s*:|^use\s+rule\s+\S+\s+as\s+(\w+)\s+with\s*:")


def _rule_files(root):
    return [root / "workflow/Snakefile"] + sorted((root / "workflow/rules").glob("*.smk"))


def rule_sources(root=REPO):
    """{rule: its text} for every rule in root's Snakefile and rules/*.smk, from
    its `rule` (or `use rule ... as NAME with`) line to the next line in
    column 0."""
    found = {}
    for smk in _rule_files(root):
        lines = smk.read_text().splitlines(True)
        for i, line in enumerate(lines):
            m = _RULE_START.match(line)
            if m:
                j = i + 1
                while j < len(lines) and (not lines[j].strip() or lines[j][0] in " \t"):
                    j += 1
                name = m.group(1) or m.group(2)
                assert name not in found, f"rule {name} is defined twice"
                found[name] = "".join(lines[i:j])
    return found


def _code_tokens(text):
    """The code's tokens (names, operators, strings, numbers), one per line,
    without comments and layout. An f-string is one token, its source text, as
    Python 3.11 gives it; Python 3.12 and later split it into parts, which are
    joined back here so a rule gives one digest under every version."""
    skip = {tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT,
            tokenize.DEDENT, tokenize.ENDMARKER}
    starts = {getattr(tokenize, n) for n in ("FSTRING_START", "TSTRING_START") if hasattr(tokenize, n)}
    ends = {getattr(tokenize, n) for n in ("FSTRING_END", "TSTRING_END") if hasattr(tokenize, n)}
    lines = text.splitlines(True)

    def source(start, end):
        (r0, c0), (r1, c1) = start, end
        if r0 == r1:
            return lines[r0 - 1][c0:c1]
        return lines[r0 - 1][c0:] + "".join(lines[r0:r1 - 1]) + lines[r1 - 1][:c1]

    out, depth, opened = [], 0, None
    for t in tokenize.generate_tokens(io.StringIO(text).readline):
        if t.type in starts:
            depth, opened = depth + 1, opened if depth else t.start
        elif t.type in ends:
            depth -= 1
            if not depth:
                out.append(source(opened, t.end))
        elif not depth and t.type not in skip:
            out.append(t.string)
    return "\n".join(out)


def _code_digest(text):
    """sha256 of the code's tokens. A comment outside a string or a change of
    layout between tokens leaves it as it is; any edit inside a string, a shell
    command included, changes it."""
    return hashlib.sha256(_code_tokens(text).encode()).hexdigest()


def heavy_files(root=REPO, sources=None):
    """The files under workflow/scripts/ and tools/ (paths relative to root) that
    a digested rule (_digested) runs or takes as input: the files its code
    names (`scripts/<file>`, `tools_dir / "<file>"`), and the files those name in
    turn (a Python import counts)."""
    sources = sources or rule_sources(root)
    local = {p.relative_to(root).as_posix(): p for d in ["workflow/scripts", "tools"]
             for p in sorted((root / d).iterdir()) if p.is_file()}
    todo = set()
    for name, text in sources.items():
        if _digested(name):
            code = _code_tokens(text)
            todo |= {"workflow/scripts/" + f
                     for f in re.findall(r"\bscripts/([\w.-]*\w)", code)}
            todo |= {"tools/" + f for f in re.findall(r'tools_dir\s*/\s*"([\w.-]*\w)"', code)}
    done = set()
    while todo:
        f = todo.pop()
        assert f in local, f"{f} is named by a rule but is not a file"
        done.add(f)
        text = local[f].read_text()
        for other, p in local.items():
            imported = p.suffix == ".py" and re.search(
                r"^\s*(?:import|from)\s+" + re.escape(p.stem) + r"\b", text, re.M)
            if other not in done and (p.name in text or imported):
                todo.add(other)
    return sorted(done)


def heavy_digests(root=REPO):
    """{(kind, name): sha256} of the digested rules (_digested, by their tokens)
    and of the files they run or read (by their bytes)."""
    sources = rule_sources(root)
    rows = {("rule", n): _code_digest(t) for n, t in sources.items() if _digested(n)}
    rows.update({("file", f): hashlib.sha256((root / f).read_bytes()).hexdigest()
                 for f in heavy_files(root, sources)})
    return rows


def recorded_heavy_digests(kinds=("rule", "file")):
    """{(kind, name): sha256} of heavy_rules.tsv's rows of these kinds."""
    rows = {}
    for line in HEAVY_RULES_TSV.read_text().splitlines():
        if line and not line.startswith("#") and not line.startswith("kind\t"):
            kind, name, sha = line.split("\t")
            if kind in kinds:
                rows[(kind, name)] = sha
    return rows


def _row_changes(now, recorded):
    """Names of the rows that differ, that are missing from the file, or that
    name something the source no longer has."""
    return sorted({key[1] for key in set(now) | set(recorded)
                   if now.get(key) != recorded.get(key)})


def heavy_changes(root=REPO):
    """The rules and files whose digest differs from heavy_rules.tsv, or that
    have no row there, or whose row names nothing that exists now."""
    return _row_changes(heavy_digests(root), recorded_heavy_digests(("rule", "file")))


def snakemake_rules(w, root=REPO):
    """(every rule Snakemake defines, {rule: container image}) for root's
    workflow with w's config, from `snakemake --list` and a Snakefile that
    includes the workflow and prints each rule's image as it is parsed."""
    probe = w.path("list_rules.smk")
    probe.write_text(
        f'include: "{root / "workflow/Snakefile"}"\n\n\n'
        "for _r in sorted(workflow.rules, key=lambda r: r.name):\n"
        '    print("IMAGE", _r.name, _r.container_img or "", sep="\\t")\n')
    res = subprocess.run(["snakemake", "--snakefile", str(probe), "--configfile",
                          str(w.path("config.yaml")), "--directory", str(w.root), "--list"],
                         text=True, capture_output=True)
    assert res.returncode == 0, res.stdout + res.stderr
    images, rules = {}, set()
    for line in res.stdout.splitlines():
        if line.startswith("IMAGE\t"):
            _, rule, image = line.split("\t")
            images[rule] = image
        elif line and not line[0].isspace():
            rules.add(line.strip())
    assert rules == set(images), (rules, images)
    return rules, images


def test_heavy_rules_unchanged(w):
    fake_pileup(w)
    rules, _ = snakemake_rules(w)
    assert rules == set(rule_sources()), (
        "the rules Snakemake defines and the rules found in workflow/Snakefile and "
        f"workflow/rules/*.smk differ: {sorted(rules ^ set(rule_sources()))}")
    changed = heavy_changes()
    assert not changed, (
        "changed since heavy_rules.tsv was recorded, or without a row there: "
        + ", ".join(changed) + ". An edit to the shell, params, input or output of "
        "a rule outside QC_ALLOWED_RULES or in QC_COSTLY_RULES, or to a file it runs "
        "or reads, can make Snakemake run it again on every finished capture. "
        + HEAVY_ROW_ADVICE)


def test_heavy_digests_see_edits(w):
    # Negative controls for the test above, on a copy of the sources.
    root = _source_copy(w, "copy")
    assert heavy_changes(root) == []
    # An f-string is one token, its source text, under every Python version.
    assert _code_tokens('x = f"a {b!r} {c:>{d}}"  # e\n') == 'x\n=\nf"a {b!r} {c:>{d}}"'
    soup = root / "workflow/rules/souporcell.smk"
    _patch(soup, "# Keep ref/alt matrices WITH", "# Keep the ref/alt matrices WITH")
    assert heavy_changes(root) == [], "a comment outside a string does not re-run a rule"
    _patch(soup, "--umi {params.extra}", "--umi --other {params.extra}")
    assert heavy_changes(root) == ["souporcell_vartrix"], heavy_changes(root)
    _patch(root / "workflow/rules/cellsnp.smk",
           'minCOUNT=config["params"]["cellsnp_lite"]["minCOUNT"],',
           'minCOUNT=config["params"]["cellsnp_lite"]["minCOUNT"] + 1,')
    assert "cellsnp_pileup" in heavy_changes(root), heavy_changes(root)
    _patch(root / "workflow/rules/popscle.smk", '"zcat {input.umi} | gzip -n > {output.umi}"',
           '"zcat {input.umi} | gzip -n -6 > {output.umi}"')
    assert "merge_umi" in heavy_changes(root), heavy_changes(root)
    for f in ["workflow/scripts/covered_variants.sh", "workflow/scripts/merge_cel.py",
              "tools/build_informative_panel.sh", "workflow/scripts/scan_depth.sh"]:
        (root / f).write_text((root / f).read_text() + "# one more line\n")
        assert f in heavy_changes(root), (f, heavy_changes(root))
    # A rule of QC_COSTLY_RULES is digested although a dry run may plan it.
    _patch(root / "workflow/rules/qc.smk", "{params.max_cov} {output.depth} 2>{log}",
           "{params.max_cov} {output.depth} 2>>{log}")
    assert "souporcell_scan_depth" in heavy_changes(root), heavy_changes(root)
    # A new rule outside QC_ALLOWED_RULES, and a new file it runs, have no row.
    (root / "workflow/scripts/new_step.py").write_text("print('new')\n")
    smk = root / "workflow/rules/popscle.smk"
    smk.write_text(smk.read_text() + '\n\nrule new_step:\n    output:\n        "x.txt",\n'
                   '    script:\n        "../scripts/new_step.py"\n')
    changed = heavy_changes(root)
    assert "new_step" in changed and "workflow/scripts/new_step.py" in changed, changed


# --- Digests of what Snakemake records of those rules' jobs -----------------------
# The configs under which `snakemake --touch --forceall` gives every digested
# rule (_digested) at least one job on the fabricated tree (cap1, short; cap2,
# long, in panel_build): the two values of souporcell's skip_remap, the panel
# built in the workflow with the read pre-filter on and a platform override for
# the long capture, and a somatic panel given per capture with non-SNV records
# dropped, each with both barcode sets and with the QC rules that are off by
# default switched on (QC_COSTLY_RULES among them); and the shipped
# config/config.yaml with only its paths filled in, so a default that a
# consumer's config leaves unset reaches the jobs as it would there.
GUARD_VARIANTS = {
    "skip_remap": ({"qc_scan_depth": True}, {}),
    "remap": ({"params": {"souporcell": {"skip_remap": False}}, "qc_scan_depth": True}, {}),
    "panel_build": ({"panel": {"build_in_workflow": True, "informative": True,
                               "common_sites": "sites.vcf.gz"},
                     "params": {"read_filter": {"max_nM": 5, "max_NH": 1},
                                "cellsnp_lite": {"platform_params": {
                                    "long": {"min_mapq": 1, "min_len": 0}}}},
                     "qc_scan_depth": True},
                    {"donors": "0101;0102;0103", "add_long": True}),
    "somatic": ({"panel_kind": "somatic", "somatic": {"non_snv": "drop"}, "qc_scan_depth": True},
                {"sites_vcf": "sites.vcf.gz"}),
    "shipped": ("config/config.yaml", {}),
}
# What Snakemake 7.32.4 records for each output (persistence.py,
# Persistence.finished) and its rerun triggers compare: the params (each one's
# repr, sorted), the input files, the container image, the conda env and the
# code. The code is Python bytecode, which differs between Python versions, so
# it is left out, and the shell command stands in for the shell text it holds.
# Snakemake records the shell command with threads and resources filled in, and
# neither is a rerun trigger, so the touch run reads a copy of the workflow
# profile with every value set to a placeholder.
RECORDED_FIELDS = ("params", "input", "shellcmd", "container_img_url", "conda_env")


def _masked_profile(w, root):
    """root's workflow profile with every set-resources value replaced by a
    placeholder, and without its conda and group settings."""
    d = w.path("profile_masked")
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir()
    prof = yaml.safe_load((root / "profiles/workflow/config.yaml").read_text())
    for k in ("use-conda", "conda-frontend", "groups"):
        prof.pop(k, None)
    for res in (prof.get("set-resources") or {}).values():
        for k, v in res.items():
            res[k] = 1 if isinstance(v, int) else (
                "1GB" if re.fullmatch(r"\d+\s*[KMGT]?B", str(v)) else "placeholder")
    (d / "config.yaml").write_text(yaml.safe_dump(prof, sort_keys=False))
    return d


def _write_variant(w, name, root=REPO):
    """w's config and captures.csv for a variant of GUARD_VARIANTS. A variant
    given as a file is root's config file with only its paths filled in."""
    overrides, captures = GUARD_VARIANTS[name]
    if isinstance(overrides, str):
        cfg = yaml.safe_load((root / overrides).read_text())
        cfg["deps"].update(captures=str(w.path("captures.csv")),
                           sites_vcf=FAKE_CONFIG["deps"]["sites_vcf"])
        cfg["outs"].update(root=str(w.out), logs=str(w.logs))
        cfg["ref"]["souporcell"]["genome_fasta"] = str(w.path("genome.fa"))
        w.path("config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    else:
        write_fake_config(w, overrides)
    rows = [fake_capture(w)] + ([fake_capture(w, "cap2", "long")]
                                if captures.get("add_long") else [])
    extra = [k for k in captures if k != "add_long"]
    for row in rows:
        row.update({k: captures[k] for k in extra})
    w.write_captures(rows, FAKE_CAPTURE_COLUMNS + extra)


def _within(path, folder):
    try:
        Path(path).relative_to(folder)
        return True
    except ValueError:
        return False


def _with_tokens(text, folders):
    """text with each folder of `folders` ({folder: token}) written as its token,
    the longest first, so a folder inside another (the scratch folder inside the
    repository, or a copy of the sources inside the scratch folder) keeps its
    own token. A folder is matched with its trailing slash, so it never matches
    the start of a longer name beside it."""
    for folder, token in sorted(folders.items(), key=lambda kv: -len(str(kv[0]))):
        text = text.replace(str(folder) + "/", token + "/")
    return text


def _sorted_with_tokens(values, folders):
    """The values with their folders written as tokens, sorted afterwards.
    Snakemake records a job's input files and params sorted as they are, so
    for a job with one input in the scratch folder and one in the repository
    the recorded order follows how those two folders' own paths sort, which
    differs from one machine to the next. Sorting the tokens' form does not."""
    return sorted(_with_tokens(str(v), folders) for v in values)


def _source_file(path, root, w):
    """True for a file of root's sources: an absolute path inside root that is
    not in w's scratch folder, unless root is a copy inside that folder."""
    p = Path(path)
    return (p.is_absolute() and p.is_file() and _within(p, root)
            and (not _within(p, w.root) or _within(root, w.root)))


def _recorded_jobs(w, root):
    """{rule: [record text]} of the records Snakemake keeps under w's
    .snakemake/metadata/ for the outputs of every digested rule (_digested):
    the output, RECORDED_FIELDS and, after each input that is a file of root's
    sources, the sha256 of its bytes, with w's folder and root written as
    tokens."""
    meta = w.root / ".snakemake" / "metadata"
    jobs = {}
    for p in sorted(meta.rglob("*")):
        if not p.is_file():
            continue
        rec = json.loads(p.read_text())
        if not _digested(rec.get("rule")):
            continue
        # A record is named by the urlsafe base64 of its output path, cut into
        # folders whose names start with @ where it is longer than a file name.
        name = "".join(part.lstrip("@") for part in p.relative_to(meta).parts)
        folders = {root: "<REPO>", w.root: "<ROOT>"}
        entry = {k: rec.get(k) for k in RECORDED_FIELDS}
        entry["output"] = base64.urlsafe_b64decode(name).decode()
        entry["input"] = _sorted_with_tokens(
            [f + " sha256:" + hashlib.sha256(Path(f).read_bytes()).hexdigest()
             if _source_file(f, root, w) else f for f in rec.get("input") or []], folders)
        entry["params"] = _sorted_with_tokens(rec.get("params") or [], folders)
        jobs.setdefault(rec["rule"], []).append(_with_tokens(
            json.dumps(entry, sort_keys=True), folders))
    return jobs


def _touch_records(w, runs):
    """{label: {rule: [record text]}} for each (label, root, variant) of `runs`:
    `snakemake --touch --forceall` with root's workflow under the variant's
    config, each on a fabricated tree of its own in w (made by fake_pileup and
    removed afterwards), all at once. Touching a job writes its record and runs
    nothing; Snakemake 7.32.4 waits a tenth of a second per job it touches, so
    the runs overlap. Rules that are not digested are left out."""
    started = []
    for label, root, variant in runs:
        v = Workdir(w.path("guard_" + label))
        v.root.mkdir()
        fake_pileup(v)
        _write_variant(v, variant, root)
        cmd = ["snakemake", "--snakefile", str(root / "workflow/Snakefile"),
               "--configfile", str(v.path("config.yaml")),
               "--workflow-profile", str(_masked_profile(v, root)), "--directory", str(v.root),
               "--cores", "1", "--nolock", "--touch", "--forceall"]
        with open(v.path("touch.log"), "w") as log:
            started.append((label, root, v, subprocess.Popen(
                cmd, stdout=log, stderr=subprocess.STDOUT, text=True)))
    records = {}
    for label, root, v, proc in started:
        proc.wait()
        assert proc.returncode == 0, (f"{label}: snakemake --touch failed\n"
                                      + v.path("touch.log").read_text()[-5000:])
        records[label] = _recorded_jobs(v, root)
        shutil.rmtree(v.root)
    return records


def _job_rows(records_by_variant):
    """{("jobs", rule): sha256} over each rule's records under every variant,
    each prefixed with its variant's name, sorted."""
    per_rule = {}
    for variant, records in records_by_variant.items():
        for rule, jobs in records.items():
            per_rule.setdefault(rule, []).extend(variant + "\n" + j for j in jobs)
    return {("jobs", rule): hashlib.sha256("\n\n".join(sorted(jobs)).encode()).hexdigest()
            for rule, jobs in per_rule.items()}


def job_digests(w, root=REPO, variants=None):
    """{("jobs", rule): sha256} for every digested rule (_digested) that has
    a job under `variants` (default: all of GUARD_VARIANTS), over what Snakemake
    records of its jobs (_recorded_jobs) on a fabricated tree per variant, made
    in w and removed again."""
    names = list(variants or GUARD_VARIANTS)
    records = _touch_records(w, [(name, root, name) for name in names])
    return _job_rows({name: records[name] for name in names})


def test_heavy_jobs_unchanged(w):
    fake_pileup(w)
    rules, _ = snakemake_rules(w)
    now = job_digests(w)
    unrecorded = sorted({r for r in rules if _digested(r)} - {name for _, name in now})
    assert not unrecorded, (
        "no config of GUARD_VARIANTS gives a job of " + ", ".join(unrecorded)
        + "; add one that does")
    changed = _row_changes(now, recorded_heavy_digests(("jobs",)))
    assert not changed, (
        "what Snakemake records of the jobs of " + ", ".join(changed) + " on the "
        "fabricated tree (their params, input files, shell command and container "
        "image, and the bytes of each repository file they take as an input) "
        "changed since heavy_rules.tsv was recorded, or has no row there. Snakemake "
        "runs a job again on a finished capture when its recorded params, input "
        "files or image change. " + HEAVY_ROW_ADVICE)


def test_heavy_jobs_see_edits_outside_rules(w):
    # A record's inputs come out in one order wherever the scratch folder and the
    # repository sit: here the two folders sort one way, then the other.
    for scratch, repo in [("/a/scratch", "/b/repo"), ("/b/scratch", "/a/repo")]:
        got = _sorted_with_tokens(
            sorted([scratch + "/out/x.tsv", repo + "/workflow/scripts/s.sh", "sites.vcf.gz"]),
            {repo: "<REPO>", scratch: "<ROOT>"})
        assert got == ["<REPO>/workflow/scripts/s.sh", "<ROOT>/out/x.tsv", "sites.vcf.gz"], got
    # Negative controls for the test above: groups of edits outside every rule's
    # text, each in its own copy of the sources, against an unedited copy, under
    # one config. Within a group, each edit changes rules no other edit changes.
    groups = {
        "base": [],
        "outside": [
            # A helper in common.smk that resolves a cellsnp param (min_mapq 20 to 25).
            ("workflow/rules/common.smk", "return cs[name] if v is None else v",
             "return (cs[name] if v is None else v) + (5 if name == 'min_mapq' else 0)"),
            # A module-level name in a rule file: popscle's chromosome list.
            ("workflow/rules/popscle.smk", "range(1, 23)", "range(1, 22)"),
            # The scan's default image, a module-level name in common.smk.
            ("workflow/rules/common.smk", "samtools:1.22--h96c455f_0",
             "samtools:1.21--h96c455f_0"),
            # A default added in the schema for a param that FAKE_CONFIG leaves
            # unset and select_empty_barcodes hands to its script.
            ("workflow/schemas/config.schema.yaml",
             "          umi_window:\n            type: array\n",
             "          umi_window:\n            type: array\n            default: [10, 200]\n"),
            # Threads and memory in the workflow profile, which are not rerun triggers.
            ("profiles/workflow/config.yaml",
             'threads: 16  # cheaper and slower: 8, or 4 with mem "16GB" (see above)\n'
             '    mem: "32GB"',
             'threads: 8  # cheaper and slower: 8, or 4 with mem "16GB" (see above)\n'
             '    mem: "16GB"')],
        "absolute": [
            # A helper that makes the sheet's relative paths absolute.
            ("workflow/rules/common.smk",
             "        return captures.loc[wildcards.capture_id, field]\n",
             "        return str(Path(captures.loc[wildcards.capture_id, field]).absolute())\n"),
            # A new line in the scan's script, a repository file the scan takes as
            # an input (the scan reads its BAM through souporcell_bam, not lookup()).
            ("workflow/scripts/covered_variants.sh", "\nset -euo pipefail\n",
             "\nset -euo pipefail\n# one more line\n"),
            # The same in the script of a rule of QC_COSTLY_RULES, which a dry run
            # may plan: the BAM pass of qc_scan_depth.
            ("workflow/scripts/scan_depth.sh", "\nset -euo pipefail\n",
             "\nset -euo pipefail\n# one more line\n")],
        # A helper that resolves the link a DVC checkout leaves for the panel.
        "resolve": [("workflow/rules/common.smk", '    return config["deps"]["sites_vcf"]\n',
                     '    return str(Path(config["deps"]["sites_vcf"]).resolve())\n')],
    }
    runs = []
    for label, edits in groups.items():
        root = _source_copy(w, label)
        for path, old, new in edits:
            _patch(root / path, old, new)
        runs.append((label, root, "skip_remap"))
    records = _touch_records(w, runs)
    rows = {label: _job_rows({"skip_remap": records[label]}) for label in groups}
    expected = {
        "outside": ["cellsnp_pileup", "merge_cel", "souporcell_covered_variants",
                    "select_empty_barcodes"],
        "absolute": ["cellsnp_pileup", "select_empty_barcodes", "split_bam_by_chromosome",
                     "souporcell_vartrix", "souporcell_covered_variants",
                     "souporcell_scan_depth"],
        "resolve": ["cellsnp_pileup", "split_vcf_by_chromosome", "souporcell_covered_variants"],
    }
    for label, rules in expected.items():
        changed = _row_changes(rows[label], rows["base"])
        for rule in rules:
            assert rule in changed, (label, rule, changed)
    assert "souporcell_vartrix" not in _row_changes(rows["outside"], rows["base"])


def print_heavy_rows():
    """heavy_rules.tsv's rows as the source gives them now, for a change that
    means to touch a digested rule (needs the unit tools)."""
    tmp = Path(tempfile.mkdtemp(prefix="sc_pileup_heavy_"))
    try:
        rows = dict(heavy_digests())
        rows.update(job_digests(Workdir(tmp)))
        order = {"rule": 0, "file": 1, "jobs": 2}
        for kind, name in sorted(rows, key=lambda k: (order[k[0]], k[1])):
            print(f"{kind}\t{name}\t{rows[(kind, name)]}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_fake_pileup_is_consistent(w):
    dirs = fake_pileup(w)
    cs, so, ps = dirs["cellsnp"], dirs["souporcell"], dirs["popscle"]
    for m in ["AD", "DP", "OTH"]:
        n_rows, n_cols, _ = _mtx_read(cs / f"cellSNP.tag.{m}.mtx")
        assert (n_rows, n_cols) == (len(FAKE_CELLSNP_RECORDS), len(FAKE_CELLS))
    assert (cs / "cellSNP.samples.tsv").read_text().split() == sorted(FAKE_CELLS)
    assert sh(f"htsfile {cs / 'cellSNP.base.vcf.gz'}").stdout.split("\t")[1].startswith(
        "VCF version 4.2 BGZF-compressed")
    with gzip.open(cs / "cellSNP.base.vcf.gz", "rt") as fh:
        base = [ln.split("\t") for ln in fh if not ln.startswith("#")]
    assert base[-1][7].strip() == "AD=0;DP=0;OTH=1", base[-1]   # other bases only
    assert (so / "barcodes.tsv").read_text().split() == FAKE_CELLS
    ids = [ln.split("\t")[2] for ln in (so / "variants.vcf").read_text().splitlines()
           if not ln.startswith("#")]
    assert ids == [FAKE_PANEL[r - 1][0] for r in FAKE_SCAN_RECORDS] and ids.count("del") == 2
    _, _, ref = _mtx_read(so / "ref.mtx")
    _, _, alt = _mtx_read(so / "alt.mtx")
    assert [e[:2] for e in ref] == [e[:2] for e in alt]          # one entry list
    assert sum(r[2] == 0 and a[2] == 0 for r, a in zip(ref, alt)) == 4  # zero lines
    with gzip.open(ps / "pileup.cel.gz", "rt") as fh:
        assert [ln.split("\t")[1] for ln in fh][1:] == sorted(FAKE_CELLS)
    with gzip.open(ps / "pileup.var.gz", "rt") as fh:
        assert sum(1 for _ in fh) - 1 == len(FAKE_POPSCLE_RECORDS)
    # The module's own metrics script reads the tree, and is the only job run.
    import pandas as pd
    res = w.snakemake([w.out / "qc/short/cap1.metrics.csv"])
    ran = re.findall(r"^(?:local)?rule (\w+):", res.stdout + res.stderr, re.M)
    assert ran == ["capture_metrics"], res.stdout + res.stderr
    m = pd.read_csv(w.out / "qc/short/cap1.metrics.csv").set_index(["engine", "barcode_set"])
    cs_umis = [FAKE_UMIS.get((r, b), (0, 0, 0)) for r in FAKE_CELLSNP_RECORDS for b in FAKE_CELLS]
    c = m.loc[("cellsnp", "cells")]
    assert (c["total_depth"], c["total_alt"], c["total_other"]) == (
        sum(x[0] + x[1] for x in cs_umis), sum(x[1] for x in cs_umis),
        sum(x[2] for x in cs_umis)) == (19, 10, 3), c
    so_umis = [FAKE_UMIS.get((r, b), (0, 0, 0)) for r in FAKE_SCAN_RECORDS for b in FAKE_CELLS
               if "," not in FAKE_PANEL[r - 1][4]]
    s = m.loc[("souporcell", "cells")]
    assert (s["n_sites"], s["n_cells"], s["total_depth"], s["total_alt"]) == (
        len(FAKE_SCAN_RECORDS), len(FAKE_CELLS), sum(x[0] + x[1] for x in so_umis),
        sum(x[1] for x in so_umis)) == (11, 4, 20, 10), s
    assert m.loc[("popscle", "cells")]["n_sites"] == len(FAKE_POPSCLE_RECORDS)
    assert m.loc[("cellsnp", "empties")]["n_cells"] == 3


# --------------------------------------------------------------------------- #
# QC tables: the writer and reader (workflow/scripts/qc_io.py), their rules
# (qc_schema.py) and the table check (check_qc_tables.py)
# --------------------------------------------------------------------------- #
def assert_qc_tables_pass(*paths, dictionary=None):
    """Run the QC table check over `paths` (tables or folders) and fail with its
    report unless every table passes. Returns the number of tables checked."""
    report = io.StringIO()
    n, n_problems = check_qc_tables.check_paths(
        [str(p) for p in paths], dictionary or check_qc_tables.DICTIONARY, out=report)
    assert n_problems == 0, report.getvalue()
    return n


DEMO_COLUMNS = [  # (table, column, key_position, type, unit, numerator, denominator, values)
    ("demo.pileup", "capture_id", "1", "id", "capture", "", "", ""),
    ("demo.pileup", "pileup_engine", "2", "category", "capture", "", "",
     "cellsnp|popscle|souporcell"),
    ("demo.pileup", "cellsnp_row", "3", "int", "site", "", "", ""),
    ("demo.pileup", "vartrix_row", "3", "int", "site", "", "", ""),
    ("demo.pileup", "panel_sample", "", "id", "sample", "", "", ""),
    ("demo.pileup", "n_umi", "", "int", "site", "UMIs", "", ""),
    ("demo.pileup", "share_alt", "", "float", "site", "ALT UMIs", "UMIs", ""),
    ("demo.pileup", "is_multirecord_pos", "", "bool", "site", "", "", ""),
    ("demo.pileup", "status_raw", "", "id", "site", "", "", ""),
    ("pairs.pileup", "capture_id", "1", "id", "capture", "", "", ""),
    ("pairs.pileup", "panel_sample_1", "2", "id", "sample pair", "", "", ""),
    ("pairs.pileup", "panel_sample_2", "3", "id", "sample pair", "", "", ""),
    ("pairs.pileup", "n_sites", "", "int", "sample pair", "sites", "", ""),
]
DEMO_DICTIONARY = "".join("\t".join(row) + "\n" for row in [
    qc_schema.REQUIRED_COLUMNS + qc_schema.OPTIONAL_COLUMNS] + [
    [t, c, k, ty, u, num, den, "", "test", "A test column.", v]
    for t, c, k, ty, u, num, den, v in DEMO_COLUMNS])
DEMO_TABLE = "".join("\t".join(row) + "\n" for row in [
    ["capture_id", "pileup_engine", "cellsnp_row", "vartrix_row", "panel_sample",
     "n_umi", "share_alt", "is_multirecord_pos", "status_raw"],
    ["cap1", "cellsnp", "2", "", "", "", "", "", ""],
    ["cap1", "cellsnp", "10", "", "0102", "0", "0.333333", "false", "ok"],
    ["cap1", "souporcell", "", "2", "0101", "3", "0.5", "true", "NA"],
    ["cap1", "souporcell", "", "10", "0103", "12", "0", "true", "NA"],
])
DEMO_PAIRS = "".join("\t".join(row) + "\n" for row in [
    ["capture_id", "panel_sample_1", "panel_sample_2", "n_sites"],
    ["cap1", "0101", "0102", "7"],
    ["cap1", "0101", "0103", "0"],
])


def _demo_dictionary(w, text=DEMO_DICTIONARY):
    p = w.path("qc_columns.tsv")
    p.write_text(text)
    return p


def _demo_frame():
    # rows out of order, ints as floats with NaN, a -0.0: the writer sorts and
    # formats them
    return pd.DataFrame({
        "capture_id": ["cap1"] * 4,
        "pileup_engine": ["souporcell", "cellsnp", "cellsnp", "souporcell"],
        "cellsnp_row": [None, 10, 2, None],
        "vartrix_row": [10, None, None, 2],
        "panel_sample": ["0103", "0102", None, "0101"],
        "n_umi": [12, 0, None, 3],
        "share_alt": [-0.0, 1 / 3, None, 0.5],
        "is_multirecord_pos": [True, False, None, True],
        "status_raw": ["NA", "ok", "", "NA"],
    })


def _pairs_frame():
    return pd.DataFrame({"capture_id": ["cap1", "cap1"], "panel_sample_1": ["0101", "0101"],
                         "panel_sample_2": ["0103", "0102"], "n_sites": [0, 7]})


def test_qc_io_writes_deterministic_tables(w):
    d = _demo_dictionary(w)
    out = w.path("qc")
    df = _demo_frame()
    assert qc_io.write_table(df, out / "demo.pileup.tsv", dictionary=d) == 4
    assert (out / "demo.pileup.tsv").read_text() == DEMO_TABLE
    qc_io.write_table(df.iloc[::-1], out / "demo.pileup.tsv.gz", dictionary=d)
    gz = (out / "demo.pileup.tsv.gz").read_bytes()
    assert gz[3] == 0 and gz[4:8] == b"\0\0\0\0", gz[:10]   # no name, mtime 0
    assert gzip.decompress(gz).decode() == DEMO_TABLE
    time.sleep(1.1)
    qc_io.write_table(df, out / "demo.pileup.tsv.gz", dictionary=d)
    assert (out / "demo.pileup.tsv.gz").read_bytes() == gz    # same bytes later
    # Text held as pandas' string dtype (as pandas 3 holds it) writes the same.
    again = w.path("again") / "demo.pileup.tsv"
    text_cols = ["capture_id", "pileup_engine", "panel_sample", "status_raw"]
    qc_io.write_table(df.astype({c: "string" for c in text_cols}), again, dictionary=d)
    assert again.read_text() == DEMO_TABLE
    # So does a frame whose index repeats a label: the writer goes by position.
    qc_io.write_table(df.set_axis([5, 5, 7, 7]), again, dictionary=d)
    assert again.read_text() == DEMO_TABLE
    assert qc_io.write_table(_pairs_frame(), out / "pairs.pileup.tsv", dictionary=d) == 2
    assert (out / "pairs.pileup.tsv").read_text() == DEMO_PAIRS
    assert qc_io.write_table(df.iloc[:0], again, dictionary=d) == 0
    assert again.read_text() == DEMO_TABLE.split("\n")[0] + "\n"
    assert sorted(p.name for p in out.iterdir()) == [
        "demo.pileup.tsv", "demo.pileup.tsv.gz", "pairs.pileup.tsv"]
    assert assert_qc_tables_pass(out, dictionary=d) == 3
    back = qc_io.read_table(out / "demo.pileup.tsv.gz", dictionary=d)
    assert back["panel_sample"].tolist() == ["", "0102", "0101", "0103"]  # text, zeros kept
    assert str(back["n_umi"].dtype) == "Int64" and back["n_umi"].isna().tolist() == [True] + [False] * 3
    assert str(back["is_multirecord_pos"].dtype) == "boolean"
    assert back["status_raw"].tolist() == ["", "ok", "NA", "NA"]
    qc_io.write_table(back, again, dictionary=d)
    assert again.read_text() == DEMO_TABLE                      # read, write: same text


def test_qc_io_writes_json_and_bytes_atomically(w):
    out = w.path("qc")
    qc_io.atomic_write_bytes(out / "a.bin", b"ab\n")
    assert (out / "a.bin").read_bytes() == b"ab\n"
    record = {"b": [1, {"z": None, "y": True}], "a": "0101", "c": 0.5, "d": "\u00e9"}
    want = ('{\n  "a": "0101",\n  "b": [\n    1,\n    {\n      "y": true,\n      "z": null\n'
            '    }\n  ],\n  "c": 0.5,\n  "d": "\\u00e9"\n}\n')
    qc_io.write_json(out / "r.json", record)
    assert (out / "r.json").read_bytes() == want.encode(), (out / "r.json").read_text()
    # The same content with its keys in another order writes the same bytes.
    qc_io.write_json(out / "r2.json", dict(reversed(list(record.items()))))
    assert (out / "r2.json").read_bytes() == want.encode()
    try:
        qc_io.write_json(out / "nan.json", {"x": float("nan")})
    except ValueError:
        pass
    else:
        raise AssertionError("write_json took NaN")
    assert sorted(p.name for p in out.iterdir()) == ["a.bin", "r.json", "r2.json"]  # no temporary file


def test_qc_io_digests(w):
    d = _demo_dictionary(w)
    out = w.path("qc")
    qc_io.write_table(_demo_frame(), out / "demo.pileup.tsv", dictionary=d)
    qc_io.write_table(_demo_frame(), out / "demo.pileup.tsv.gz", dictionary=d)
    want = hashlib.sha256(DEMO_TABLE.encode()).hexdigest()
    assert qc_io.sha256_bytes(DEMO_TABLE.encode()) == want
    assert qc_io.sha256_file(out / "demo.pileup.tsv") == want
    assert qc_io.sha256_file(out / "demo.pileup.tsv.gz") == want   # decompressed content
    (out / "two.gz").write_bytes(gzip.compress(b"ab") + gzip.compress(b"c"))
    assert qc_io.sha256_file(out / "two.gz") == qc_io.sha256_bytes(b"abc")  # two members


def _naive_text(frame):
    """The text a writer without the table rules would write for `frame`: its
    columns and rows as given, a missing value empty."""
    lines = ["\t".join(frame.columns)]
    for row in frame.itertuples(index=False):
        lines.append("\t".join("" if pd.isna(v) else str(v) for v in row))
    return "\n".join(lines) + "\n"


# Faulty frames, each with what the check reports on the table a writer without
# the rules would write, and what qc_io.write_table says when it refuses it.
# (what, table, change to the frame, the check's problem, the writer's message)
WRITER_AND_CHECK_REFUSE = [
    ("a category word not listed", "demo.pileup",
     lambda f: f.assign(pileup_engine=["vartrix", "cellsnp", "cellsnp", "souporcell"]),
     "category word not listed", "category word the dictionary does not list"),
    ("an id written None (astype(str) of a missing id)", "demo.pileup",
     lambda f: f.assign(panel_sample=["0103", "0102", "None", "0101"]),
     "missing value written as a word", "reads as a missing value"),
    ("an id written n/a, which pandas reads as missing", "demo.pileup",
     lambda f: f.assign(panel_sample=["0103", "n/a", None, "0101"]),
     "missing value written as a word", "reads as a missing value"),
    ("NA in an int column", "demo.pileup", lambda f: f.assign(n_umi=[12, 0, "NA", 3]),
     "missing value written as a word", "is type int but holds text"),
    ("a share above 1", "demo.pileup", lambda f: f.assign(share_alt=[7.5, 0.1, None, 0.5]),
     "share outside 0 to 1", "outside 0 to 1"),
    ("a fraction in an int column", "demo.pileup",
     lambda f: f.assign(n_umi=[1.5, 0, None, 3]), "type", "fractions"),
    ("an integer outside int64", "demo.pileup",
     lambda f: f.assign(n_umi=pd.Series([2 ** 64, 0, None, 3], dtype=object)),
     "integer outside int64", "n_umi is type int but holds an integer outside int64"),
    ("a word in a bool column", "demo.pileup",
     lambda f: f.assign(is_multirecord_pos=["yes"] * 4), "type", "is type bool but holds"),
    ("an empty key part", "demo.pileup",
     lambda f: f.assign(capture_id=["cap1", "", "cap1", "cap1"]),
     "empty key part", "empty key part capture_id"),
    ("two columns of one key position filled", "demo.pileup",
     lambda f: f.assign(vartrix_row=[10, 1, None, 2]),
     "two columns of one key position filled", "more than one of cellsnp_row|vartrix_row"),
    ("a key written twice", "demo.pileup",
     lambda f: f.assign(cellsnp_row=[None, 2, 2, None]).iloc[[2, 1, 0, 3]],
     "key written twice", "key(s) written twice"),
    ("a tab in an id", "demo.pileup",
     lambda f: f.assign(panel_sample=["0103", "01\t02", None, "0101"]),
     "row shape", "holds a tab, a line break or a NUL character"),
    ("a NUL character in an id", "demo.pileup",
     lambda f: f.assign(panel_sample=["0103", "01\x0002", None, "0101"]),
     "NUL character", "panel_sample holds a tab, a line break or a NUL character"),
    ("a column not in the dictionary", "demo.pileup", lambda f: f.assign(extra="x"),
     "not in the dictionary", "columns not in the dictionary ['extra']"),
    ("a column written twice", "demo.pileup", lambda f: pd.concat([f, f[["n_umi"]]], axis=1),
     "a column name appears twice", "column(s) ['n_umi'] appear more than once"),
    ("a symmetric pair written in reverse", "pairs.pileup",
     lambda f: f.assign(panel_sample_1=["0101", "0102"], panel_sample_2=["0103", "0101"]),
     "pair not sorted", "pair panel_sample_1, panel_sample_2 not sorted"),
]


def test_qc_io_refuses_what_the_check_refuses(w):
    d = _demo_dictionary(w)
    out = w.path("qc")
    frames = {"demo.pileup": _demo_frame, "pairs.pileup": _pairs_frame}
    for what, table, change, problem, message in WRITER_AND_CHECK_REFUSE:
        frame = change(frames[table]())
        code, report = _check(w, {table + ".tsv": _naive_text(frame)})
        assert code == 1 and problem in report, f"{what}: check should report {problem!r}\n{report}"
        try:
            qc_io.write_table(frame, out / (table + ".tsv.gz"), dictionary=d)
        except ValueError as e:
            assert message in str(e), f"{what}: {e}"
        else:
            raise AssertionError("the writer took " + what)
        assert not out.exists() or not list(out.iterdir()), list(out.iterdir())  # nothing left


def test_qc_io_refuses_values_of_the_wrong_kind(w):
    # Refusals that follow a column's declared type, whatever dtype holds the
    # values: object (pandas 2's text) or pandas' string dtype (pandas 3's).
    d = _demo_dictionary(w)
    out = w.path("qc")
    for dtype in (object, "string"):
        bad = {
            "an id held as a number": (
                lambda f: f.assign(panel_sample=[103, 102, None, 101]),
                "panel_sample is text (id or category) but holds a value that is not text"),
            "text in an int column": (
                lambda f: f.assign(n_umi=pd.Series(["12", "0", None, "3"], dtype=dtype)),
                "n_umi is type int but holds text"),
            "text in a float column": (
                lambda f: f.assign(share_alt=pd.Series(["0.5", "0", None, "0.5"], dtype=dtype)),
                "share_alt is type float but holds text"),
            "booleans in an int column": (
                lambda f: f.assign(n_umi=[True, False, None, True]),
                "n_umi is type int but holds booleans"),
        }
        for what, (change, message) in bad.items():
            try:
                qc_io.write_table(change(_demo_frame()), out / "demo.pileup.tsv.gz", dictionary=d)
            except ValueError as e:
                assert message in str(e), f"{what} ({dtype}): {e}"
            else:
                raise AssertionError(f"the writer took {what} ({dtype})")
    try:
        qc_io.write_table(_demo_frame(), out / "unknown.pileup.tsv", dictionary=d)
    except KeyError as e:
        assert "has no rows in the column dictionary" in str(e), e
    else:
        raise AssertionError("the writer took a table the dictionary does not list")
    bad_dictionary = _demo_dictionary(w, DEMO_DICTIONARY.replace(
        "demo.pileup\tn_umi\t\tint", "demo.pileup\tn_umi\t\tfloat"))
    try:
        qc_io.write_table(_demo_frame(), out / "demo.pileup.tsv", dictionary=bad_dictionary)
    except ValueError as e:
        assert "n_umi is float; an n_ column is int" in str(e), e
    else:
        raise AssertionError("the writer took a dictionary that breaks its rules")
    try:  # a failure while writing leaves neither the table nor a temporary file
        with qc_io._atomic_binary(out / "demo.pileup.tsv") as fh:
            fh.write(b"half a table")
            raise RuntimeError("stopped")
    except RuntimeError:
        pass
    assert not out.exists() or list(out.iterdir()) == [], list(out.iterdir())


def _refused(frame, path, dictionary, message):
    try:
        qc_io.write_table(frame, path, dictionary=dictionary)
    except ValueError as e:
        assert message in str(e), e
    else:
        raise AssertionError("the writer took it: " + message)


def test_qc_io_writer_edges(w):
    d = _demo_dictionary(w)
    out = w.path("qc") / "demo.pileup.tsv"
    # A table is named by its file, as the check names it.
    try:
        qc_io.write_table(_demo_frame(), out, table="pairs.pileup", dictionary=d)
    except ValueError as e:
        assert "is table demo.pileup by its name" in str(e), e
    else:
        raise AssertionError("the writer took a table name that is not the file's")
    # A share is judged as it will be written: a rounding residue outside 0 to 1
    # is written as 0 or 1, and a value that six significant figures write as 1
    # is 1; any other value outside the range is refused.
    frame = _demo_frame().assign(share_alt=[1 + 2e-16, -2.7e-17, None, 1.0000001])
    qc_io.write_table(frame, out, dictionary=d)
    shares = [ln.split("\t")[6] for ln in out.read_text().splitlines()[1:]]
    assert shares == ["", "0", "1", "1"], shares   # rows in key order
    assert_qc_tables_pass(out, dictionary=d)
    _refused(_demo_frame().assign(share_alt=[-1e-9, 0.5, None, 0.5]), out, d,
             "share_alt is a share but holds a value outside 0 to 1")
    # Integers: outside int64 as unsigned or as Python ints, and floats that are
    # not whole or that are 2^53 or more (no longer every integer).
    for what, values, message in [
            ("uint64 above int64", pd.Series([2 ** 64 - 1, 0, 1, 3], dtype="uint64"),
             "holds an integer outside int64"),
            ("a Python int below int64", pd.Series([-2 ** 63 - 1, 0, None, 3], dtype=object),
             "holds an integer outside int64"),
            ("1e20 as a float", [1e20, 0, None, 3], "holds a float of 2^53 or more"),
            ("2^53 + 1 held as a float", [float(2 ** 53 + 1), 0, None, 3],
             "holds a float of 2^53 or more"),
            ("infinity", [float("inf"), 0, None, 3], "holds fractions or infinities")]:
        _refused(_demo_frame().assign(n_umi=values), out, d, "n_umi is type int but " + message)
    qc_io.write_table(_demo_frame().assign(n_umi=[2 ** 53 - 1, 0, None, -2 ** 52]), out,
                      dictionary=d)
    assert_qc_tables_pass(out, dictionary=d)
    assert sorted(p.name for p in w.path("qc").iterdir()) == ["demo.pileup.tsv"]


def test_qc_io_imports_beside_a_script(w):
    # Snakemake 7.32 runs a copy of a script from .snakemake/scripts/ and adds
    # the script's own folder to sys.path, so `import qc_io` finds the module
    # beside it, and qc_io finds the dictionary from its own location.
    wf = w.path("workflow")
    (wf / "scripts").mkdir(parents=True)
    (wf / "schemas").mkdir()
    for f in ["qc_io.py", "qc_schema.py"]:
        shutil.copy2(SCRIPTS / f, wf / "scripts")
    shutil.copy2(REPO / "workflow/schemas/qc_columns.tsv", wf / "schemas")
    (wf / "scripts/probe.py").write_text(
        "import qc_io\n"
        "tables, problems = qc_io.qc_schema.read_dictionary()\n"
        "with open(snakemake.output[0], 'w') as fh:\n"
        "    fh.write(qc_io.__file__ + '\\n' + str(qc_io.DICTIONARY) + '\\n')\n"
        "    fh.write(str(len(tables)) + '\\n')\n")
    (wf / "Snakefile").write_text(
        'rule probe:\n    output:\n        "probe.txt",\n    script:\n'
        '        "scripts/probe.py"\n')
    res = subprocess.run(["snakemake", "--snakefile", str(wf / "Snakefile"),
                          "--directory", str(w.root), "--cores", "1", "probe.txt"],
                         text=True, capture_output=True)
    assert res.returncode == 0, res.stdout + res.stderr
    module, dictionary, _ = w.path("probe.txt").read_text().splitlines()
    assert Path(module).resolve() == (wf / "scripts/qc_io.py").resolve(), module
    assert Path(dictionary) == (wf / "schemas/qc_columns.tsv").resolve(), dictionary


def test_qc_io_streams_matrix_market(w):
    entries = [(r, c, r * c) for r in range(1, 6) for c in range(1, 6)]
    files = {
        "cellsnp.mtx": _mtx_text("integer", 5, 5, entries, "\t", "%"),
        "vartrix.mtx": _mtx_text("real", 5, 5, entries, " ", "% written by sprs"),
    }
    for name, text in files.items():
        w.path(name).write_text(text)
    _gz(w.path("cellsnp.mtx.gz"), files["cellsnp.mtx"])
    for name in ["cellsnp.mtx", "vartrix.mtx", "cellsnp.mtx.gz"]:
        h = qc_io.read_mtx_header(w.path(name))
        assert (h.n_rows, h.n_cols, h.n_entries, h.n_header_lines) == (5, 5, 25, 3)
        chunks = list(qc_io.iter_mtx(w.path(name), chunk_size=10))
        assert [len(c[0]) for c in chunks] == [10, 10, 5], name
        got = [tuple(int(x) for x in e) for c in chunks for e in zip(*c)]
        assert got == entries and chunks[0][2].dtype.kind == "i", name
    w.path("frac.mtx").write_text(_mtx_text("real", 2, 2, [(1, 1, 0.5)], " ", "%"))
    try:
        list(qc_io.iter_mtx(w.path("frac.mtx")))
    except ValueError as e:
        assert "a value is not an integer" in str(e), e
    else:
        raise AssertionError("a fraction in a count matrix passed")
    assert list(qc_io.iter_mtx(w.path("frac.mtx"), values="float"))[0][2].tolist() == [0.5]
    w.path("empty.mtx").write_text(_mtx_text("integer", 3, 2, [], "\t", "%"))
    assert list(qc_io.iter_mtx(w.path("empty.mtx"))) == []
    # What it does not check, as its docstring says: an entry count other than
    # the size line's and an index outside the dimensions pass as written.
    w.path("loose.mtx").write_text(_mtx_text("integer", 2, 2, [(3, 9, 1)], "\t", "%")
                                   .replace("2\t2\t1\n", "2\t2\t5\n"))
    assert [e.tolist() for e in next(qc_io.iter_mtx(w.path("loose.mtx")))] == [[3], [9], [1]]


def _check(w, files, dictionary=None):
    """(exit code, report) of check_qc_tables.py over a folder of `files`."""
    d = w.path("tables")
    if d.exists():
        shutil.rmtree(d)
    d.mkdir()
    for name, text in files.items():
        (d / name).write_bytes(text.encode())
    res = subprocess.run([sys.executable, str(HERE / "check_qc_tables.py"),
                          "--dictionary", str(dictionary or _demo_dictionary(w)), str(d)],
                         text=True, capture_output=True)
    return res.returncode, res.stdout + res.stderr


def test_check_qc_tables_passes_good_tables(w):
    code, out = _check(w, {"demo.pileup.tsv": DEMO_TABLE, "pairs.pileup.tsv": DEMO_PAIRS})
    assert code == 0 and "checked 2 table(s), 2 passed: PASS" in out, out
    # A dictionary that lists tables, and none of them found: a check of nothing.
    code, out = _check(w, {})
    assert code == 1 and "lists 2 table(s) and none was found" in out, out
    # The shipped dictionary is well formed; while it lists no table, an empty
    # folder passes.
    tables, problems = qc_schema.read_dictionary()
    assert problems == [], problems
    if not tables:
        code, out = _check(w, {}, dictionary=qc_schema.DICTIONARY)
        assert code == 0 and "checked 0 table(s), 0 passed: PASS" in out, out


def test_qc_io_reads_barcode_axes(w):
    # The barcode axes in file order; the digest and the line count from one
    # read.
    _gz(w.path("list.tsv.gz"), "B-1\nA-1\n0101-1\n")
    assert qc_io.read_barcode_list(w.path("list.tsv.gz")) == ["B-1", "A-1", "0101-1"]
    w.path("plain.tsv").write_text("B-1\nA-1")                 # no final line end
    assert qc_io.read_barcode_list(w.path("plain.tsv")) == ["B-1", "A-1"]
    _gz(w.path("pileup.cel.gz"), "#DROPLET_ID\tBARCODE\tNUM.READ\tNUM.UMI\tNUM.UMIwSNP\t"
        "NUM.SNP\n0\tA-1\t3\t2\t1\t1\n1\tNA\t3\t2\t1\t1\n")
    assert qc_io.read_popscle_barcodes(w.path("pileup.cel.gz")) == ["A-1", "NA"]
    assert qc_io.sha256_and_lines(w.path("list.tsv.gz")) == (_sha("B-1\nA-1\n0101-1\n"), 3)
    assert qc_io.sha256_and_lines(w.path("plain.tsv")) == (_sha("B-1\nA-1"), 1)


def test_compare_golden_json_skips_commit_keys_and_log_digests(w):
    record = {"module": "sc_pileup", "git_commit": "aaa", "git_dirty": False,
              "consumer_commit": "c1",
              "inputs": {"panel": {"n_records": 12, "git_commit": "x"}},
              "producer": {"log_sha256": {"a.log": "1"}, "n_logs_read": 1},
              "tables": [{"n_rows": 3, "git_dirty": True}]}
    later = {"tables": [{"n_rows": 3}], "git_dirty": True, "module": "sc_pileup",
             "producer": {"n_logs_read": 1, "log_sha256": {"a.log": "2"}},
             "inputs": {"panel": {"git_commit": "y", "n_records": 12}}, "git_commit": "bbb"}

    def compare(fresh_record):
        for d, rec in (("golden", record), ("fresh", fresh_record)):
            (w.path(d) / "qc").mkdir(parents=True, exist_ok=True)
            (w.path(d) / "qc/run.json").write_text(json.dumps(rec, indent=2))
            (w.path(d) / "qc/table.tsv").write_text("capture_id\ncap1\n")
        res = subprocess.run([sys.executable, str(REPO / ".tests/integration/compare_golden.py"),
                              str(w.path("golden")), str(w.path("fresh"))],
                             text=True, capture_output=True)
        return res.returncode, res.stdout

    code, out = compare(later)   # other commits, log digests, key order and layout: the same
    assert code == 0 and "OK:      2" in out, out
    changed = copy.deepcopy(later)
    changed["inputs"]["panel"]["n_records"] = 13
    code, out = compare(changed)
    assert code == 1 and "DIFFER:  qc/run.json" in out, out


def _lines_of(text):
    return text.splitlines(True)


def test_check_qc_tables_negative_controls(w):
    head, *rows = _lines_of(DEMO_TABLE)
    swap_cols = "".join("\t".join([f[0], f[4], f[1], f[2], f[3]] + f[5:])
                        for f in (ln.split("\t") for ln in [head] + rows))
    controls = [  # (what, file name, text, the problem the check must report)
        ("a repeated key row", "demo.pileup.tsv", head + rows[0] + rows[0] + "".join(rows[1:]),
         "key written twice"),
        ("two runs of one capture stacked", "demo.pileup.tsv", DEMO_TABLE + "".join(rows),
         "row order"),
        ("rows out of order", "demo.pileup.tsv", head + rows[2] + rows[0] + rows[1] + rows[3],
         "row order"),
        ("an int key in text order (10 before 2)", "demo.pileup.tsv",
         head + rows[1] + rows[0] + rows[2] + rows[3], "row order"),
        ("nan in a float column", "demo.pileup.tsv",
         head + rows[0] + rows[1].replace("0.333333", "nan") + "".join(rows[2:]),
         "missing value written as a word"),
        ("a key column after a value column", "demo.pileup.tsv", swap_cols,
         "key columns first"),
        ("a dictionary column missing", "pairs.pileup.tsv",
         "".join(ln.rsplit("\t", 1)[0] + "\n" for ln in _lines_of(DEMO_PAIRS)),
         "in the dictionary but not in the table"),
        ("an int written as 3.0", "demo.pileup.tsv",
         head + rows[0] + rows[1] + rows[2].replace("\t3\t", "\t3.0\t") + rows[3], "type"),
        ("a bool written as True", "demo.pileup.tsv",
         head + rows[0] + rows[1].replace("false", "False") + "".join(rows[2:]), "type"),
        ("a short row", "demo.pileup.tsv", head + rows[0].rsplit("\t", 1)[0] + "\n"
         + "".join(rows[1:]), "row shape"),
        ("CRLF line ends", "demo.pileup.tsv", DEMO_TABLE.replace("\n", "\r\n"), "line ends"),
        ("a table the dictionary does not list", "other.pileup.tsv", DEMO_TABLE,
         "has no rows in the dictionary"),
    ]
    for what, name, text, problem in controls:
        code, out = _check(w, {name: text})
        assert code == 1 and problem in out, f"{what}: expected '{problem}'\n{out}"
    # A column that keeps a tool's own word (ends in _raw) may hold NA: DEMO_TABLE
    # has two, and passes.
    assert _check(w, {"demo.pileup.tsv": DEMO_TABLE})[0] == 0


def test_check_qc_tables_holds_the_dictionary_to_its_rules(w):
    rows = DEMO_DICTIONARY.splitlines(True)

    def row(table, column, key, kind, values=""):
        return "\t".join([table, column, key, kind, "x", "", "", "", "test", "A column.",
                          values]) + "\n"

    controls = [  # (what, dictionary text, the problem the check must report)
        ("an unknown type", DEMO_DICTIONARY.replace("\tbool\t", "\tboolean\t"), "type 'boolean'"),
        ("a gap in the key positions", DEMO_DICTIONARY.replace(
            "pairs.pileup\tpanel_sample_2\t3", "pairs.pileup\tpanel_sample_2\t4"),
         "key positions [1, 2, 4]"),
        ("capture_id not first", DEMO_DICTIONARY.replace(
            "pairs.pileup\tcapture_id\t1", "pairs.pileup\tcapture_id\t"), "capture_id must be"),
        ("a column listed twice", DEMO_DICTIONARY + rows[-1], "listed twice"),
        ("a renamed header column", DEMO_DICTIONARY.replace("blind_to", "blind"),
         "header must be"),
        ("a record index declared id (row 10 would sort before row 2)",
         DEMO_DICTIONARY + row("idx.pileup", "capture_id", "1", "id")
         + row("idx.pileup", "panel_record_idx", "2", "id"),
         "panel_record_idx is id; this key part is int"),
        ("a position declared category", DEMO_DICTIONARY + row("pos.pileup", "capture_id", "1", "id")
         + row("pos.pileup", "pos", "2", "category"), "pos is category; this key part is int"),
        ("an n_ column declared float", DEMO_DICTIONARY.replace(
            "demo.pileup\tn_umi\t\tint", "demo.pileup\tn_umi\t\tfloat"),
         "n_umi is float; an n_ column is int"),
        ("a share_ column declared int", DEMO_DICTIONARY.replace(
            "demo.pileup\tshare_alt\t\tfloat", "demo.pileup\tshare_alt\t\tint"),
         "share_alt is int; a share_ column is float"),
        ("a float key part", DEMO_DICTIONARY + row("f.pileup", "capture_id", "1", "id")
         + row("f.pileup", "depth", "2", "float"), "depth is a float key part"),
        ("a category that lists no values", DEMO_DICTIONARY.replace(
            "\tcellsnp|popscle|souporcell\n", "\t\n"),
         "pileup_engine is category and lists no values; a column with an open vocabulary is id"),
        ("a _raw column declared category", DEMO_DICTIONARY + row("raw.pileup", "capture_id", "1", "id")
         + row("raw.pileup", "status_raw", "", "category", "NA|ok"),
         "status_raw is category; a _raw column keeps a tool's own words and is id"),
        ("a key position shared by columns that are not file rows",
         DEMO_DICTIONARY.replace("pairs.pileup\tpanel_sample_2\t3", "pairs.pileup\tpanel_sample_2\t2")
         .replace("pairs.pileup\tn_sites\t\t", "pairs.pileup\tn_sites\t3\t"),
         "only file rows (*_row, popscle_snp_id) share a position"),
    ]
    for what, text, problem in controls:
        d = w.path("bad_dictionary.tsv")
        d.write_text(text)
        code, out = _check(w, {"demo.pileup.tsv": DEMO_TABLE}, dictionary=d)
        assert code == 1 and problem in out, f"{what}: expected '{problem}'\n{out}"


# Lines of a job that a dry run prints and that differ between two runs of one
# plan: its id, why it is planned, and the temporary files a dry run says it
# would remove after it (printed where the scheduler happens to be).
_DROPPED_JOB_LINES = re.compile(
    r"^    (jobid|reason|priority):|^Would remove temporary output ")


def _printed_jobs(stdout):
    """{rule: [job text]} from a dry run's printed jobs: each job's lines
    (inputs, outputs, log, wildcards, resources) without the lines in
    _DROPPED_JOB_LINES, blank lines and time stamps."""
    jobs, rule, lines = {}, None, []

    def close():
        if rule:
            jobs.setdefault(rule, []).append("\n".join(lines))

    for line in stdout.splitlines():
        m = re.match(r"^(?:local)?(?:rule|checkpoint) (\w+):$", line)
        if m or line.startswith("Job stats:") or re.match(r"^\[.+\]$", line):
            close()
            rule, lines = (m.group(1), [line]) if m else (None, [])
        elif rule and line.strip() and not _DROPPED_JOB_LINES.match(line):
            lines.append(line.rstrip())
    close()
    return jobs


def test_outs_qc_default_and_override(w):
    for f in ["pileup.bam", "barcodes.tsv.gz", "sites.vcf.gz", "genome.fa"]:
        w.path(f).touch()
    w.write_captures([dict(capture_id="cap1", platform="short", bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])
    # A Snakefile that includes the workflow and writes the variable out.
    show = w.path("show_qc_dir.smk")
    show.write_text(
        f'include: "{REPO / "workflow/Snakefile"}"\n\n\n'
        'rule show_qc_dir:\n    output:\n        "qc_dir.txt",\n    run:\n'
        '        with open(output[0], "w") as fh:\n'
        '            fh.write(str(qc_dir) + "\\n")\n')

    def qc_dir_and_jobs(overrides, moved=None):
        """(qc_dir, the dry run's text, {rule: its jobs, sorted}). Each job is
        its printed lines (inputs, outputs, log, wildcards, shell) without its
        id and reason; with `moved`, that folder is written as <outs.root>/qc
        in the jobs."""
        w.write_config(overrides)
        w.path("qc_dir.txt").unlink(missing_ok=True)
        res = subprocess.run(["snakemake", "--snakefile", str(show), "--configfile",
                              str(w.path("config.yaml")), "--directory", str(w.root),
                              "--cores", "1", "qc_dir.txt"], text=True, capture_output=True)
        assert res.returncode == 0, res.stdout + res.stderr
        plan = w.snakemake(dry=True, env=dict(os.environ, PYTHONHASHSEED="0")).stdout
        text = plan.replace(str(moved) + "/", str(w.out / "qc") + "/") if moved else plan
        jobs = {rule: sorted(texts) for rule, texts in _printed_jobs(text).items()}
        return w.path("qc_dir.txt").read_text().strip(), plan, jobs

    default, plan, jobs = qc_dir_and_jobs({"qc": True})
    assert default == str(w.out / "qc"), default
    for f in ["panel_records.pileup.tsv.gz", "matrices.pileup.tsv", "cells.pileup.tsv.gz"]:
        assert str(w.out / "qc/short/cap1" / f) in plan, (f, plan)
    elsewhere = w.path("elsewhere/qc")
    custom, custom_plan, custom_jobs = qc_dir_and_jobs(
        {"qc": True, "outs": {"qc": str(elsewhere)}}, moved=elsewhere)
    assert custom == str(elsewhere), custom
    # Only the per-capture QC tables move, each with its own job: with the
    # moved folder written back, every job is as it was. The metrics CSVs stay
    # under <outs.root>/qc.
    assert custom_jobs == jobs, (custom_jobs, jobs)
    assert set(jobs) >= {"capture_metrics", "cohort_metrics", "qc_panel_axis", "qc_panel_records",
                         "collect_pileup_tables"}
    for f in ["panel_records.pileup.tsv.gz", "matrices.pileup.tsv", "cells.pileup.tsv.gz"]:
        moved_path, default_path = elsewhere / "short/cap1" / f, w.out / "qc/short/cap1" / f
        assert str(moved_path) in custom_plan and str(default_path) not in custom_plan, f
    for f in ["cohort_metrics.csv", "short/cap1.metrics.csv"]:
        assert str(w.out / "qc" / f) in custom_plan and str(elsewhere / f) not in custom_plan
    w.write_config({"outs": {"qcc": "x"}})              # the outs block stays closed
    res = w.snakemake(dry=True, check=False)
    assert res.returncode != 0 and "qcc" in res.stdout + res.stderr


# --------------------------------------------------------------------------- #
# The pileup tables (rule collect_pileup_tables, scripts/collect_pileup_tables.py),
# read from fake_pileup's matrices
# --------------------------------------------------------------------------- #
PILEUP_TABLE_FILES = {"matrices": "matrices.pileup.tsv", "cells": "cells.pileup.tsv.gz"}
# The columns of matrices.pileup.tsv after its key and status, in this order.
MATRIX_CHECKS = [
    "n_rows_header", "n_cols_header", "n_entries_header", "n_entries_lines",
    "n_rows_axis", "n_cols_axis", "n_cols_axis_repeated",
    "n_entries_row_out_of_range", "n_entries_col_out_of_range", "n_entries_repeated",
    "n_entries_non_integer", "n_entries_negative", "n_entries_zero",
    "n_rows_with_entry", "n_rows_with_positive", "n_cols_with_entry", "n_cols_with_positive",
    "n_entries_without_dp_entry", "n_entries_above_dp", "n_rows_sum_differs_from_base_info",
    "n_lines_unpaired", "n_zero_lines"]
_ = None  # an empty value: the check does not apply to the file
# fake_pileup's matrices, counted by hand from the FAKE_* tables.
#  cellsnp: 10 rows (FAKE_CELLSNP_RECORDS) x 4 barcodes. DP has an entry wherever
#    REF + ALT > 0 (15; every row but the other-bases-only record 11), AD wherever
#    ALT > 0 (9, on 7 rows), OTH wherever other > 0 (3: records 3, 9 and 11, in
#    two barcodes). Every value is above 0 and every row sum equals the base VCF.
#  popscle: 10 SNPs x 4 droplets; a plp line per (record, barcode) of FAKE_UMIS on
#    those records (18), which touch every SNP and every droplet.
#  souporcell: 11 rows (FAKE_SCAN_RECORDS) x 4 barcodes; one line list for both
#    files, 20 lines (none on the two-ALT record 4). 11 lines are 0 in ref.mtx
#    and 11 in alt.mtx, 4 of them the same lines (the zero lines of records 3 and
#    9 and of the deletion's two rows). REF is above 0 on 8 rows and in 3
#    barcodes (TTTT-1 has none), ALT on 7 rows and in all 4 barcodes.
FAKE_MATRIX_CHECKS = {
    ("cellsnp", "AD"): (10, 4, 9, 9, 10, 4, 0, 0, 0, 0, 0, 0, 0, 7, 7, 4, 4, 0, 0, 0, _, _),
    ("cellsnp", "DP"): (10, 4, 15, 15, 10, 4, 0, 0, 0, 0, 0, 0, 0, 9, 9, 4, 4, _, _, 0, _, _),
    ("cellsnp", "OTH"): (10, 4, 3, 3, 10, 4, 0, 0, 0, 0, 0, 0, 0, 3, 3, 2, 2, _, _, 0, _, _),
    ("popscle", "plp"): (_, _, _, 18, 10, 4, 0, 0, 0, 0, _, _, _, 10, _, 4, _, _, _, _, _, _),
    ("souporcell", "alt"): (11, 4, 20, 20, 11, 4, 0, 0, 0, 0, 0, 0, 11, 10, 7, 4, 4,
                            _, _, _, 0, 4),
    ("souporcell", "ref"): (11, 4, 20, 20, 11, 4, 0, 0, 0, 0, 0, 0, 11, 10, 8, 4, 3,
                            _, _, _, 0, 4),
}
# The empties set: FAKE_EMPTY_RECORDS x 3 barcodes, one molecule each (REF at
# record 1, ALT at record 7, other at record 8).
FAKE_EMPTY_MATRIX_CHECKS = {
    ("cellsnp", "AD"): (3, 3, 1, 1, 3, 3, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, _, _),
    ("cellsnp", "DP"): (3, 3, 2, 2, 3, 3, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 2, _, _, 0, _, _),
    ("cellsnp", "OTH"): (3, 3, 1, 1, 3, 3, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, _, _, 0, _, _),
}


# The columns of matrices.pileup.tsv on how each file begins, and popscle's
# numbering: (banner_raw, n_comment_lines, n_rows_axis_misnumbered,
# n_cols_axis_misnumbered). fake_pileup writes the engines' own first lines.
FIRST_LINE_COLUMNS = ["banner_raw", "n_comment_lines", "n_rows_axis_misnumbered",
                      "n_cols_axis_misnumbered"]
CELLSNP_BANNER = "%%MatrixMarket matrix coordinate integer general"
VARTRIX_BANNER = "%%MatrixMarket matrix coordinate real general"
PLP_HEADER = "#DROPLET_ID SNP_ID ALLELES BASEQS"
FAKE_FIRST_LINES = {
    **{("cellsnp", m): (CELLSNP_BANNER, 1, _, _) for m in ["AD", "DP", "OTH"]},
    ("popscle", "plp"): (PLP_HEADER, _, 0, 0),
    **{("souporcell", m): (VARTRIX_BANNER, 1, _, _) for m in ["alt", "ref"]},
}


def _pileup_table_paths(w, sets=("cells", "empties")):
    """{(set, unit): path} of cap1's pileup tables under the default outs.qc."""
    qc = w.out / "qc/short/cap1"
    return {(s, u): (qc / "empties" if s == "empties" else qc) / f
            for s in sets for u, f in PILEUP_TABLE_FILES.items()}


def _run_pileup_tables(w, sets=("cells", "empties")):
    """Run collect_pileup_tables on w's finished tree, check that it is the only
    job and that its tables pass the table check, and return {(set, unit):
    frame} read with qc_io."""
    paths = _pileup_table_paths(w, sets)
    res = w.snakemake(list(paths.values()))
    ran = re.findall(r"^(?:local)?rule (\w+):", res.stdout + res.stderr, re.M)
    assert ran == ["collect_pileup_tables"], res.stdout + res.stderr
    assert_qc_tables_pass(*paths.values())
    return {k: qc_io.read_table(p) for k, p in paths.items()}


def _rows_by(frame, key, columns):
    """{key values: (status, values of `columns`, None where empty)}."""
    out = {}
    for rec in frame.to_dict("records"):
        assert rec["capture_id"] == "cap1", rec
        status = rec.get("matrix_status")
        out[tuple(rec[k] for k in key)] = (
            status, tuple(None if pd.isna(rec[c]) else int(rec[c]) for c in columns))
    return out


def _first_lines_by(frame):
    """{(pileup_engine, matrix): the FIRST_LINE_COLUMNS values, None where empty}."""
    out = {}
    for rec in frame.to_dict("records"):
        out[(rec["pileup_engine"], rec["matrix"])] = tuple(
            None if pd.isna(rec[c]) or rec[c] == "" else
            (rec[c] if c == "banner_raw" else int(rec[c]))
            for c in FIRST_LINE_COLUMNS)
    return out


def _rewrite_gz(path, lines):
    """_rewrite for a gzipped file."""
    path.unlink()
    _gz(path, "\n".join(lines) + "\n")


def _gz_lines(path):
    with gzip.open(path, "rt") as fh:
        return fh.read().splitlines()


def _rewrite(path, lines):
    """Replace a file with `lines`. The file is removed first, so a file that is
    a link is replaced and its target left as it is."""
    path.unlink()
    path.write_text("\n".join(lines) + "\n")


def test_pileup_tables_matrices(w):
    fake_pileup(w)
    tables = _run_pileup_tables(w)
    got = _rows_by(tables[("cells", "matrices")], ["pileup_engine", "matrix"], MATRIX_CHECKS)
    assert got == {k: ("read", v) for k, v in FAKE_MATRIX_CHECKS.items()}, got
    got = _rows_by(tables[("empties", "matrices")], ["pileup_engine", "matrix"], MATRIX_CHECKS)
    assert got == {k: ("read", v) for k, v in FAKE_EMPTY_MATRIX_CHECKS.items()}, got
    assert list(tables[("cells", "matrices")]["matrix"]) == ["AD", "DP", "OTH", "plp", "alt",
                                                             "ref"]
    assert _first_lines_by(tables[("cells", "matrices")]) == FAKE_FIRST_LINES
    # The module's defaults (cellsnp only, cells only): the cellsnp rows alone, and
    # no empties folder.
    shutil.rmtree(w.out / "qc/short/cap1")
    write_fake_config(w, {"engines": ["cellsnp"], "barcode_sets": ["cells"]})
    tables = _run_pileup_tables(w, sets=("cells",))
    got = _rows_by(tables[("cells", "matrices")], ["pileup_engine", "matrix"], MATRIX_CHECKS)
    assert got == {k: ("read", v) for k, v in FAKE_MATRIX_CHECKS.items() if k[0] == "cellsnp"}
    assert not (w.out / "qc/short/cap1/empties").exists()


def test_pileup_tables_record_departures(w):
    # One tampered file per check. Each departure is a count, a file that cannot
    # be parsed is a row marked unreadable, and the job and the table check pass.
    dirs = fake_pileup(w)
    cs, so, em = dirs["cellsnp"], dirs["souporcell"], dirs["empties_cellsnp"]
    # DP: a size line that states 20 entries over 15 lines.
    dp = (cs / "cellSNP.tag.DP.mtx").read_text().splitlines()
    _rewrite(cs / "cellSNP.tag.DP.mtx", dp[:2] + ["10\t4\t20"] + dp[3:])
    # AD: barcode AAAA-1 (column 1) at record 2 (row 2) gets ALT 3 where DP is 1,
    # and a line on row 99 of 10.
    ad = (cs / "cellSNP.tag.AD.mtx").read_text().splitlines()
    assert "2\t1\t1" in ad
    _rewrite(cs / "cellSNP.tag.AD.mtx", ad[:2] + ["10\t4\t10"]
             + [("2\t1\t3" if ln == "2\t1\t1" else ln) for ln in ad[3:]] + ["99\t1\t3"])
    # OTH: its first entry written twice.
    oth = (cs / "cellSNP.tag.OTH.mtx").read_text().splitlines()
    _rewrite(cs / "cellSNP.tag.OTH.mtx", oth[:2] + ["10\t4\t4"] + oth[3:] + oth[3:4])
    # vartrix: the first two lines of alt.mtx swapped, and one more zero line (on
    # the two-ALT record's row 4) at the end of both files.
    for name in ["ref", "alt"]:
        m = (so / (name + ".mtx")).read_text().splitlines()
        body = m[3:]
        if name == "alt":
            body = [body[1], body[0]] + body[2:]
        _rewrite(so / (name + ".mtx"), m[:2] + ["11 4 21"] + body + ["4 1 0"])
    # The empties set: DP with a value that is not a number, AD with -1 and OTH
    # with 0.5 in place of their one entry.
    for name, value in [("DP", "x"), ("AD", "-1"), ("OTH", "0.5")]:
        m = (em / f"cellSNP.tag.{name}.mtx").read_text().splitlines()
        _rewrite(em / f"cellSNP.tag.{name}.mtx",
                 m[:3] + ["\t".join(m[3].split("\t")[:2] + [value])] + m[4:])
    tables = _run_pileup_tables(w)
    got = _rows_by(tables[("cells", "matrices")], ["pileup_engine", "matrix"], MATRIX_CHECKS)
    want = {k: ("read", v) for k, v in FAKE_MATRIX_CHECKS.items()}
    want[("cellsnp", "DP")] = ("read", (10, 4, 20, 15, 10, 4, 0, 0, 0, 0, 0, 0, 0, 9, 9, 4, 4,
                                        _, _, 0, _, _))
    want[("cellsnp", "AD")] = ("read", (10, 4, 10, 10, 10, 4, 0, 1, 0, 0, 0, 0, 0, 7, 7, 4, 4,
                                        0, 1, 1, _, _))
    want[("cellsnp", "OTH")] = ("read", (10, 4, 4, 4, 10, 4, 0, 0, 0, 1, 0, 0, 0, 3, 3, 2, 2,
                                         _, _, 1, _, _))
    want[("souporcell", "alt")] = ("read", (11, 4, 21, 21, 11, 4, 0, 0, 0, 0, 0, 0, 12, 11, 7,
                                            4, 4, _, _, _, 2, 5))
    want[("souporcell", "ref")] = ("read", (11, 4, 21, 21, 11, 4, 0, 0, 0, 0, 0, 0, 12, 11, 8,
                                            4, 3, _, _, _, 2, 5))
    assert got == want, got
    got = _rows_by(tables[("empties", "matrices")], ["pileup_engine", "matrix"], MATRIX_CHECKS)
    assert got == {
        # AD read beside a DP that could not be: its two checks against DP empty.
        ("cellsnp", "AD"): ("read_sibling_unreadable", (3, 3, 1, 1, 3, 3, 0, 0, 0, 0, 0, 1, 0,
                                                        1, 0, 1, 0, _, _, 1, _, _)),
        ("cellsnp", "DP"): ("unreadable", (_, _, _, _, 3, 3, 0) + (_,) * 15),
        ("cellsnp", "OTH"): ("read", (3, 3, 1, 1, 3, 3, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0,
                                      _, _, 1, _, _)),
    }, got
    log = (w.logs / "qc/short/cap1/pileup_tables.log").read_text()
    assert "cellsnp DP could not be read" in log, log
    # A matrix that cannot be read leaves the engine's barcodes with empty counts.
    cells = tables[("empties", "cells")]
    assert list(cells["counts_status"]) == ["unreadable"] * 3, cells
    assert list(cells["cellsnp_col"]) == [1, 2, 3] and cells["n_sites_entry"].isna().all()


# The columns of cells.pileup.tsv.gz after its key and status, in this order.
CELL_COUNTS = ["cellsnp_col", "vartrix_col", "n_sites_entry", "n_sites_ref", "n_sites_alt",
               "n_sites_both", "n_sites_either", "n_sites_other_only", "n_umi_ref", "n_umi_alt",
               "n_umi_other", "n_zero_lines"]
# fake_pileup's barcodes, counted by hand from FAKE_UMIS over each engine's records
# (FAKE_CELLSNP_RECORDS, FAKE_SCAN_RECORDS). Example, AAAA-1 in cellsnp: REF at
# records 1, 7 and 8 (1, 2 and 1 molecules), ALT at 2 and 8, other bases only at 3
# and 11, so 6 sites with an entry, 4 with REF or ALT and 1 with both. In
# souporcell it also has the zero lines of record 3 and of the deletion's two rows.
FAKE_CELL_COUNTS = {
    ("cellsnp", "AAAA-1"): (1, _, 6, 3, 2, 1, 4, 2, 4, 2, 2, _),
    ("cellsnp", "CCCC-1"): (2, _, 4, 2, 2, 0, 4, 0, 2, 3, 0, _),
    ("cellsnp", "GGGG-1"): (3, _, 3, 2, 2, 1, 3, 0, 2, 2, 0, _),
    ("cellsnp", "TTTT-1"): (4, _, 5, 1, 3, 0, 4, 1, 1, 3, 1, _),
    ("souporcell", "AAAA-1"): (_, 2, 7, 3, 2, 1, 4, _, 4, 2, _, 3),
    ("souporcell", "CCCC-1"): (_, 1, 6, 4, 2, 0, 6, _, 4, 3, _, 0),
    ("souporcell", "GGGG-1"): (_, 4, 3, 2, 2, 1, 3, _, 2, 2, _, 0),
    ("souporcell", "TTTT-1"): (_, 3, 4, 0, 3, 0, 3, _, 0, 3, _, 1),
}
FAKE_EMPTY_CELL_COUNTS = {  # one molecule each: REF, other, ALT
    ("cellsnp", "ACAC-1"): (1, _, 1, 1, 0, 0, 1, 0, 1, 0, 0, _),
    ("cellsnp", "ATAT-1"): (2, _, 1, 0, 0, 0, 0, 1, 0, 0, 1, _),
    ("cellsnp", "CACA-1"): (3, _, 1, 0, 1, 0, 1, 0, 0, 1, 0, _),
}


def test_pileup_tables_cells(w):
    fake_pileup(w)
    tables = _run_pileup_tables(w)
    cells = tables[("cells", "cells")]
    got = _rows_by(cells, ["pileup_engine", "barcode"], CELL_COUNTS)
    assert got == {k: (None, v) for k, v in FAKE_CELL_COUNTS.items()}, got
    assert set(cells["counts_status"]) == {"counted"}
    got = _rows_by(tables[("empties", "cells")], ["pileup_engine", "barcode"], CELL_COUNTS)
    assert got == {k: (None, v) for k, v in FAKE_EMPTY_CELL_COUNTS.items()}, got
    # Every entry holds a REF or ALT molecule, other bases only (cellsnp) or a zero
    # line (souporcell), and the molecules add up to each matrix's total.
    c = cells.set_index("pileup_engine")
    rest = c["n_sites_other_only"].fillna(0) + c["n_zero_lines"].fillna(0)
    assert (c["n_sites_entry"] == c["n_sites_either"] + rest).all()
    assert (c["n_sites_either"] == c["n_sites_ref"] + c["n_sites_alt"] - c["n_sites_both"]).all()
    m = tables[("cells", "matrices")].set_index(["pileup_engine", "matrix"])
    for engine, alt in [("cellsnp", "AD"), ("souporcell", "alt")]:
        assert c.loc[engine, "n_umi_alt"].sum() == 10
        assert (c.loc[engine, "n_sites_entry"] > 0).sum() == m.loc[(engine, alt), "n_cols_axis"]


def test_pileup_tables_cells_axis(w):
    # A barcode with no entry is a row of zeros; a barcode written twice is one
    # row at its first column with the counts of both columns.
    dirs = fake_pileup(w)
    so, cs = dirs["souporcell"], dirs["cellsnp"]
    _rewrite(so / "barcodes.tsv", FAKE_CELLS + ["ZZZZ-1"])
    _rewrite(cs / "cellSNP.samples.tsv", sorted(FAKE_CELLS) + ["AAAA-1"])
    oth = (cs / "cellSNP.tag.OTH.mtx").read_text().splitlines()
    _rewrite(cs / "cellSNP.tag.OTH.mtx", oth[:2] + ["10\t5\t4"] + oth[3:] + ["1\t5\t1"])
    tables = _run_pileup_tables(w, sets=("cells",))
    got = _rows_by(tables[("cells", "cells")], ["pileup_engine", "barcode"], CELL_COUNTS)
    want = {k: (None, v) for k, v in FAKE_CELL_COUNTS.items()}
    want[("souporcell", "ZZZZ-1")] = (None, (_, 5, 0, 0, 0, 0, 0, _, 0, 0, _, 0))
    # AAAA-1's second column holds other bases only at record 1.
    want[("cellsnp", "AAAA-1")] = (None, (1, _, 7, 3, 2, 1, 4, 3, 4, 2, 3, _))
    assert got == want, got
    m = tables[("cells", "matrices")].set_index(["pileup_engine", "matrix"])
    assert m.loc[("cellsnp", "DP"), "n_cols_axis_repeated"] == 1
    assert m.loc[("souporcell", "ref"), "n_cols_axis"] == 5


def test_pileup_tables_record_more_departures(w):
    # The departures test_pileup_tables_record_departures leaves out: a column
    # out of range, an AD entry where DP has none, a 0 in a cellSNP-lite matrix, a
    # barcode written twice, a vartrix file that cannot be parsed beside one with
    # an extra comment line, and popscle's files out of their numbering.
    dirs = fake_pileup(w)
    cs, so, ps = dirs["cellsnp"], dirs["souporcell"], dirs["popscle"]
    # cellsnp: AAAA-1 written again as a fifth barcode; DP gains a line at column
    # 9; AD gains ALT 1 at record 3 (row 3) of AAAA-1 (column 1), which has other
    # bases only there and so no DP entry, and a 0 at row 1, column 1 (DP 1).
    _rewrite(cs / "cellSNP.samples.tsv", sorted(FAKE_CELLS) + ["AAAA-1"])
    dp = (cs / "cellSNP.tag.DP.mtx").read_text().splitlines()
    _rewrite(cs / "cellSNP.tag.DP.mtx", dp[:2] + ["10\t4\t16"] + dp[3:] + ["1\t9\t1"])
    ad = (cs / "cellSNP.tag.AD.mtx").read_text().splitlines()
    assert "3\t1\t1" not in ad and "1\t1\t0" not in ad
    _rewrite(cs / "cellSNP.tag.AD.mtx", ad[:2] + ["10\t4\t11"] + ad[3:] + ["3\t1\t1", "1\t1\t0"])
    # vartrix: alt.mtx is not a MatrixMarket file; ref.mtx has a second comment line.
    _rewrite(so / "alt.mtx", ["garbage"])
    ref = (so / "ref.mtx").read_text().splitlines()
    _rewrite(so / "ref.mtx", ref[:2] + ["% a second comment line"] + ref[2:])
    # popscle: DROPLET_IDs reversed, SNP_IDs from 1, and plp gains a line out of
    # range on both numbers and a copy of its first data line.
    cel = _gz_lines(ps / "pileup.cel.gz")
    ids = [ln.split("\t", 1)[0] for ln in cel[1:]][::-1]
    _rewrite_gz(ps / "pileup.cel.gz", cel[:1] + [i + "\t" + ln.split("\t", 1)[1]
                                                 for i, ln in zip(ids, cel[1:])])
    var = _gz_lines(ps / "pileup.var.gz")
    _rewrite_gz(ps / "pileup.var.gz", var[:1] + [str(int(ln.split("\t", 1)[0]) + 1) + "\t"
                                                 + ln.split("\t", 1)[1] for ln in var[1:]])
    plp = _gz_lines(ps / "pileup.plp.gz")
    _rewrite_gz(ps / "pileup.plp.gz", plp + ["4\t-1\t0\tF", plp[1]])
    tables = _run_pileup_tables(w, sets=("cells",))
    m = tables[("cells", "matrices")]
    got = _rows_by(m, ["pileup_engine", "matrix"], MATRIX_CHECKS)
    want = {
        ("cellsnp", "AD"): ("read", (10, 4, 11, 11, 10, 5, 1, 0, 0, 0, 0, 0, 1, 8, 8, 4, 4,
                                     1, 0, 1, _, _)),
        ("cellsnp", "DP"): ("read", (10, 4, 16, 16, 10, 5, 1, 0, 1, 0, 0, 0, 0, 9, 9, 4, 4,
                                     _, _, 0, _, _)),
        ("cellsnp", "OTH"): ("read", (10, 4, 3, 3, 10, 5, 1, 0, 0, 0, 0, 0, 0, 3, 3, 2, 2,
                                      _, _, 0, _, _)),
        ("popscle", "plp"): ("read", (_, _, _, 20, 10, 4, 0, 1, 1, 1, _, _, _, 10, _, 4,
                                      _, _, _, _, _, _)),
        # alt cannot be parsed, so ref's checks against it are empty.
        ("souporcell", "alt"): ("unreadable", (_, _, _, _, 11, 4, 0) + (_,) * 15),
        ("souporcell", "ref"): ("read_sibling_unreadable", (11, 4, 20, 20, 11, 4, 0, 0, 0, 0,
                                                            0, 0, 11, 10, 8, 4, 3, _, _, _,
                                                            _, _)),
    }
    assert got == want, got
    first = dict(FAKE_FIRST_LINES)
    first[("popscle", "plp")] = (PLP_HEADER, _, 10, 4)
    first[("souporcell", "alt")] = ("garbage", _, _, _)
    first[("souporcell", "ref")] = (VARTRIX_BANNER, 2, _, _)
    assert _first_lines_by(m) == first, _first_lines_by(m)
    log = (w.logs / "qc/short/cap1/pileup_tables.log").read_text()
    assert "souporcell alt could not be read" in log, log
    # vartrix's barcodes keep their rows, with empty counts.
    c = tables[("cells", "cells")]
    so_cells = c[c.pileup_engine == "souporcell"]
    assert sorted(so_cells["barcode"]) == sorted(FAKE_CELLS) and set(so_cells["counts_status"]) == {
        "unreadable"} and so_cells["n_sites_entry"].isna().all(), so_cells


def _run_collector(w, name, inputs, check=True):
    """collect_pileup_tables.py from the command line on `inputs` ({input name:
    path}), writing matrices.pileup.tsv in its own folder: (the completed
    process, the table read with qc_io or None, the log's text)."""
    d = w.path("collector_" + name)
    d.mkdir()
    cmd = [sys.executable, str(SCRIPTS / "collect_pileup_tables.py"), "--capture-id", "cap1",
           "--log", str(d / "run.log"), "--output", f"matrices={d / 'matrices.pileup.tsv'}"]
    for k, v in inputs.items():
        cmd += ["--input", f"{k}={v}"]
    res = subprocess.run(cmd, text=True, capture_output=True)
    if check:
        assert res.returncode == 0, res.stdout + res.stderr
        assert_qc_tables_pass(d / "matrices.pileup.tsv")
    table = d / "matrices.pileup.tsv"
    log = (d / "run.log").read_text() if (d / "run.log").exists() else ""
    return res, qc_io.read_table(table) if table.exists() else None, log


def test_pileup_tables_popscle_first_line(w):
    # popscle's reader takes each file's first line as its header, and so does
    # the collector: a plp without its header line loses its first data line,
    # and banner_raw shows which line was taken. A plp that cannot be
    # decompressed is unreadable, with its axes filled.
    ps = fake_pileup(w)["popscle"]
    plp = _gz_lines(ps / "pileup.plp.gz")
    assert plp[0] == PLP_HEADER.replace(" ", "\t") and plp[1] == "0\t0\t0\tF"
    for name, edit, status, values, banner in [
        ("no_header", lambda p: _rewrite_gz(p, plp[1:]), "read",
         (_, _, _, 17, 10, 4, 0, 0, 0, 0, _, _, _, 10, _, 4) + (_,) * 6, "0 0 0 F"),
        ("not_gzip", lambda p: p.write_bytes(b"\x1f\x8b not gzip"), "unreadable",
         (_, _, _, _, 10, 4, 0) + (_,) * 15, None),
    ]:
        files = {f: w.path(f"{name}.{f}.gz") for f in ["var", "cel", "plp"]}
        for f, path in files.items():
            shutil.copy(ps / f"pileup.{f}.gz", path)
        edit(files["plp"])
        res, table, log = _run_collector(w, name, {"popscle_" + f: p for f, p in files.items()})
        assert _rows_by(table, ["pileup_engine", "matrix"], MATRIX_CHECKS) == {
            ("popscle", "plp"): (status, values)}, (name, table)
        assert _first_lines_by(table) == {("popscle", "plp"): (banner, _, 0, 0)}, name
    assert "popscle plp could not be read" in log, log


def test_pileup_tables_cells_without_site_file(w):
    # An engine whose site file cannot be read has its matrix rows unreadable
    # and no cell rows: without the site file the counts have no denominator.
    cs = fake_pileup(w)["cellsnp"]
    d = w.path("collector_no_site_file")
    d.mkdir()
    out = {"matrices": d / "matrices.pileup.tsv", "cells": d / "cells.pileup.tsv.gz"}
    cmd = [sys.executable, str(SCRIPTS / "collect_pileup_tables.py"), "--capture-id", "cap1",
           "--log", str(d / "run.log")] + [x for u, f in out.items()
                                           for x in ["--output", f"{u}={f}"]]
    for f, name in [("base", "missing.base.vcf.gz"), ("samples", "cellSNP.samples.tsv"),
                    ("dp", "cellSNP.tag.DP.mtx"), ("ad", "cellSNP.tag.AD.mtx"),
                    ("oth", "cellSNP.tag.OTH.mtx")]:
        cmd += ["--input", f"cellsnp_{f}={cs / name}"]
    res = subprocess.run(cmd, text=True, capture_output=True)
    assert res.returncode == 0, res.stdout + res.stderr
    assert_qc_tables_pass(*out.values())
    m = qc_io.read_table(out["matrices"])
    assert list(m["matrix_status"]) == ["unreadable"] * 3 and m["n_rows_axis"].isna().all(), m
    assert len(qc_io.read_table(out["cells"])) == 0
    assert "the cellsnp site or barcode file could not be read" in (d / "run.log").read_text()


def test_pileup_tables_stop_on_memory_error(w):
    # Only a file that cannot be opened or parsed is recorded as unreadable. Out
    # of memory, the job stops and writes no table, so a sound file is never
    # recorded as broken. The collector runs with qc_io.iter_mtx made to raise
    # MemoryError, as reading a matrix too large for the job would.
    cs = fake_pileup(w)["cellsnp"]
    d = w.path("collector_memory")
    d.mkdir()
    args = ["--capture-id", "cap1", "--log", str(d / "run.log"),
            "--output", f"matrices={d / 'matrices.pileup.tsv'}"]
    for f, name in [("base", "base.vcf.gz"), ("samples", "samples.tsv"), ("dp", "tag.DP.mtx"),
                    ("ad", "tag.AD.mtx"), ("oth", "tag.OTH.mtx")]:
        args += ["--input", f"cellsnp_{f}={cs / ('cellSNP.' + name)}"]
    script = SCRIPTS / "collect_pileup_tables.py"
    code = ("import runpy, sys\n"
            f"sys.path.insert(0, {str(SCRIPTS)!r})\n"
            "import qc_io\n"
            "def no_memory(*args, **kwargs):\n"
            "    raise MemoryError('made up by the unit test')\n"
            "qc_io.iter_mtx = no_memory\n"
            f"sys.argv = [{str(script)!r}] + {args!r}\n"
            f"runpy.run_path({str(script)!r}, run_name='__main__')\n")
    res = subprocess.run([sys.executable, "-c", code], text=True, capture_output=True)
    assert res.returncode != 0 and "MemoryError" in res.stderr, res.stdout + res.stderr
    assert not (d / "matrices.pileup.tsv").exists()
    assert "could not be read" not in (d / "run.log").read_text()


# --------------------------------------------------------------------------- #
# #16 somatic site panels
# --------------------------------------------------------------------------- #
def _somatic_workdir(w, captures_rows=None, columns=None):
    w.bgzip_vcf(DATA / "somatic_sites.vcf", "sites.vcf.gz")
    for f in ["pileup.bam", "pileup.bam.bai", "barcodes.tsv.gz", "genome.fa"]:
        w.path(f).touch()
    rows = captures_rows or [dict(capture_id="cap1", platform="short",
                                  bam=w.path("pileup.bam"),
                                  barcodes=w.path("barcodes.tsv.gz"))]
    w.write_captures(rows, columns or ["capture_id", "platform", "bam", "barcodes"])


def test_somatic_rejects_informative(w):
    _somatic_workdir(w)
    w.write_config({"panel_kind": "somatic", "panel": {"informative": True}})
    res = w.snakemake(dry=True, check=False)
    assert res.returncode != 0, "dry run should fail"
    out = res.stdout + res.stderr
    assert "germline-only panel filter(s) are set: panel.informative" in out, out


def test_somatic_rejects_common_sites_and_build(w):
    _somatic_workdir(w)
    w.write_config({"panel_kind": "somatic",
                    "panel": {"build_in_workflow": True, "common_sites": "x.vcf.gz"}})
    res = w.snakemake(dry=True, check=False)
    out = res.stdout + res.stderr
    assert res.returncode != 0
    assert "panel.build_in_workflow, panel.common_sites" in out, out


def test_somatic_warn_counts(w):
    _somatic_workdir(w)
    w.write_config({"panel_kind": "somatic"})
    report = w.out / "sites/cap1/site_types.tsv"
    w.snakemake([report])
    r = read_tsv(report).iloc[0].to_dict()
    assert r == {
        "capture_id": "cap1", "n_records": "5", "n_biallelic_snv": "3",
        "n_non_snv": "2", "n_multiallelic": "0", "n_mnv": "1", "n_indel": "1",
        "n_other": "0", "non_snv_action": "kept",
    }, r
    log = (w.logs / "sites/cap1/site_types.log").read_text()
    assert "WARNING: 2 of 5 record(s)" in log, log
    # warn mode: engines still pile at the original VCF, after the check
    dry = w.snakemake(dry=True).stdout
    assert "--regionsVCF " + str(w.path("sites.vcf.gz")) in dry, dry
    assert "biallelic_snv" not in dry


def test_somatic_drop(w):
    _somatic_workdir(w)
    w.write_config({"panel_kind": "somatic", "somatic": {"non_snv": "drop"}})
    sub = w.out / "sites/cap1/biallelic_snv.vcf.gz"
    w.snakemake([sub])
    assert vcf_ids(sub) == ["snv1", "snv2", "snv3"], vcf_ids(sub)
    r = read_tsv(w.out / "sites/cap1/site_types.tsv").iloc[0]
    assert r["non_snv_action"] == "dropped"
    dry = w.snakemake(dry=True).stdout
    assert "--regionsVCF " + str(sub) in dry, dry


def test_somatic_all_snv_action_none(w):
    _somatic_workdir(w)
    snv_only = w.path("snv_only.vcf")
    snv_only.write_text("".join(
        l for l in (DATA / "somatic_sites.vcf").read_text().splitlines(True)
        if l.startswith("#") or "\tsnv" in l))
    w.bgzip_vcf(snv_only, "sites.vcf.gz")
    w.write_config({"panel_kind": "somatic", "somatic": {"non_snv": "drop"}})
    report = w.out / "sites/cap1/site_types.tsv"
    w.snakemake([report])
    r = read_tsv(report).iloc[0]
    assert (r["n_non_snv"], r["non_snv_action"]) == ("0", "none"), r.to_dict()


def test_germline_capture_skips_site_check(w):
    cols = ["capture_id", "platform", "bam", "barcodes", "panel_kind"]
    rows = [
        dict(capture_id="germ", platform="short", bam=w.path("pileup.bam"),
             barcodes=w.path("barcodes.tsv.gz"), panel_kind=""),
        dict(capture_id="som", platform="short", bam=w.path("pileup.bam"),
             barcodes=w.path("barcodes.tsv.gz"), panel_kind="somatic"),
    ]
    _somatic_workdir(w, rows, cols)
    w.write_config()
    dry = w.snakemake(dry=True).stdout
    assert "sites/som/site_types.tsv" in dry
    assert "sites/germ/" not in dry


def test_bad_panel_kind(w):
    cols = ["capture_id", "platform", "bam", "barcodes", "panel_kind"]
    rows = [dict(capture_id="c", platform="short", bam=w.path("pileup.bam"),
                 barcodes=w.path("barcodes.tsv.gz"), panel_kind="tumour")]
    _somatic_workdir(w, rows, cols)
    w.write_config()
    res = w.snakemake(dry=True, check=False)
    assert res.returncode != 0 and "unknown panel_kind" in res.stdout + res.stderr


# --------------------------------------------------------------------------- #
# #17 nM/NH read pre-filter
# --------------------------------------------------------------------------- #
# data/reads.sam: 6 reads over chrT:100 (A>G), 2 barcodes, one UMI each.
#   r1 A nM0 NH1 | r2 G nM1 NH1 | r3 G nM7 NH1 | r4 A nM0 NH2 | r5 G nM2 NH1
#   r6 A, no nM/NH tags (kept: the filter only drops reads that fail it)
# Each read carries UR as well as UB: cellsnp-lite's default --UMItag Auto reads
# UR, and a fixture with UB only yields DP = 0 (real Cell Ranger BAMs have both).
def _reads_workdir(w):
    sh(f"samtools view -b -o {w.path('pileup.bam')} {DATA / 'reads.sam'}"
       f" && samtools index {w.path('pileup.bam')}")
    sh(f"gzip -c {DATA / 'read_barcodes.tsv'} > {w.path('barcodes.tsv.gz')}")
    w.bgzip_vcf(DATA / "read_sites.vcf", "sites.vcf.gz")
    w.path("genome.fa").touch()
    w.write_captures([dict(capture_id="cap1", platform="short",
                           bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])


def mtx_total(path):
    with open(path) as fh:
        body = [ln.split() for ln in fh if not ln.startswith("%")][1:]
    return sum(int(float(v)) for _, _, v in body)


def test_read_filter_off_is_noop(w):
    _reads_workdir(w)
    w.write_config({"params": {"read_filter": {"max_nM": None, "max_NH": None}}})
    dry = w.snakemake(dry=True).stdout
    assert "read_filter_bam" not in dry
    assert "--samFile " + str(w.path("pileup.bam")) in dry
    w.snakemake()
    cs = w.out / "cellsnp/short/cap1"
    assert mtx_total(cs / "cellSNP.tag.DP.mtx") == 6
    assert mtx_total(cs / "cellSNP.tag.AD.mtx") == 3


def test_read_filter_on_drops_nm_nh(w):
    _reads_workdir(w)
    w.write_config({"params": {"read_filter": {"max_nM": 5, "max_NH": 1}}})
    w.snakemake()
    cs = w.out / "cellsnp/short/cap1"
    # r3 (nM 7, ALT) and r4 (NH 2, REF) are gone: DP 6 -> 4, AD 3 -> 2
    assert mtx_total(cs / "cellSNP.tag.DP.mtx") == 4
    assert mtx_total(cs / "cellSNP.tag.AD.mtx") == 2
    log = (w.logs / "read_filter/short/cap1.log").read_text()
    assert "reads in:  6" in log and "reads out: 4" in log, log
    assert "reads lacking nM (kept): 1" in log, log
    assert "reads lacking NH (kept): 1" in log and "WARNING" not in log, log
    assert not (w.out / "read_filter/short/cap1/filtered.bam").exists()  # temp()


def test_read_filter_warns_when_tag_absent(w):
    _reads_workdir(w)
    # same reads with every nM tag stripped (as in e.g. a minimap2 BAM)
    sam = w.path("no_nm.sam")
    sam.write_text("".join(
        "\t".join(f for f in ln.rstrip("\n").split("\t")
                  if not f.startswith("nM:")) + "\n"
        for ln in (DATA / "reads.sam").read_text().splitlines(True)))
    sh(f"samtools view -b -o {w.path('pileup.bam')} {sam}"
       f" && samtools index {w.path('pileup.bam')}")
    w.write_config({"params": {"read_filter": {"max_nM": 5, "max_NH": None}}})
    res = w.snakemake()
    log = (w.logs / "read_filter/short/cap1.log").read_text()
    assert "reads lacking nM (kept): 6" in log and "NH" not in log, log
    assert "WARNING: no read in" in log and "nM cap removes nothing" in log, log
    assert "nM cap removes nothing" in res.stdout + res.stderr


# --------------------------------------------------------------------------- #
# #18 per-platform MAPQ / length
# --------------------------------------------------------------------------- #
def _cellsnp_cmds(dry_stdout):
    """{bam basename: 'cellsnp-lite ...' shell line} from a dry run with -p."""
    import re
    cmds = {}
    for m in re.finditer(r"cellsnp-lite --samFile (\S+).*", dry_stdout):
        cmds[Path(m.group(1)).name] = " ".join(m.group(0).split())
    return cmds


def _mixed_platform_workdir(w):
    for f in ["s.bam", "l.bam", "barcodes.tsv.gz", "sites.vcf.gz", "genome.fa"]:
        w.path(f).touch()
    w.write_captures(
        [dict(capture_id="cap_short", platform="short", bam=w.path("s.bam"),
              barcodes=w.path("barcodes.tsv.gz")),
         dict(capture_id="cap_long", platform="long", bam=w.path("l.bam"),
              barcodes=w.path("barcodes.tsv.gz"))],
        ["capture_id", "platform", "bam", "barcodes"])


def test_platform_params_mixed(w):
    _mixed_platform_workdir(w)
    w.write_config({"params": {"cellsnp_lite": {"platform_params": {
        "short": {}, "long": {"min_mapq": 7, "min_len": 200}}}}})
    cmds = _cellsnp_cmds(w.snakemake(dry=True).stdout)
    assert "--minMAPQ 20 --minLEN 30" in cmds["s.bam"], cmds
    assert "--minMAPQ 7 --minLEN 200" in cmds["l.bam"], cmds


def test_platform_params_fallback(w):
    _mixed_platform_workdir(w)
    # long overrides MAPQ only -> min_len falls back to the global 30;
    # no platform_params at all for short -> global values
    w.write_config({"params": {"cellsnp_lite": {"platform_params": {
        "long": {"min_mapq": 1}}}}})
    cmds = _cellsnp_cmds(w.snakemake(dry=True).stdout)
    assert "--minMAPQ 20 --minLEN 30" in cmds["s.bam"], cmds
    assert "--minMAPQ 1 --minLEN 30" in cmds["l.bam"], cmds


def test_platform_params_rejects_unknown_platform(w):
    _mixed_platform_workdir(w)
    w.write_config({"params": {"cellsnp_lite": {"platform_params": {
        "shrot": {"min_mapq": 1}}}}})
    res = w.snakemake(dry=True, check=False)
    out = res.stdout + res.stderr
    assert res.returncode != 0 and "shrot" in out, out


def test_cellsnp_pins_read_admission(w):
    # cellsnp-lite 1.2.2's cell tag, UMI tag and depth cap are on the command
    # line; --exclFLAG is not, so cellsnp-lite still derives it from the UMI
    # mode. platform_args come after them, so a flag there (here --UMItag UB)
    # wins.
    _mixed_platform_workdir(w)
    w.write_config({"params": {"cellsnp_lite": {"platform_args": {
        "short": "--UMItag UB", "long": ""}}}})
    cmds = _cellsnp_cmds(w.snakemake(dry=True).stdout)
    pinned = "--cellTAG CB --UMItag UR --maxDEPTH 0"
    for cmd in cmds.values():
        assert pinned in cmd, cmd
        assert "--exclFLAG" not in cmd, cmd
    short = cmds["s.bam"]
    assert "--gzip --UMItag UB" in short, short
    assert short.index("--UMItag UR") < short.index("--UMItag UB"), short
    assert "--UMItag UB" not in cmds["l.bam"], cmds["l.bam"]


def test_shipped_config_long_placeholder(w):
    # the repo's config/config.yaml long-read placeholder is what long jobs get
    shipped = yaml.safe_load((REPO / "config/config.yaml").read_text())
    pp = shipped["params"]["cellsnp_lite"]["platform_params"]
    _mixed_platform_workdir(w)
    w.write_config({"params": {"cellsnp_lite": {"platform_params": pp}}})
    cmds = _cellsnp_cmds(w.snakemake(dry=True).stdout)
    assert "--minMAPQ 20 --minLEN 30" in cmds["s.bam"], cmds
    assert ("--minMAPQ %d --minLEN %d" % (pp["long"]["min_mapq"], pp["long"]["min_len"])
            in cmds["l.bam"]), cmds


# --------------------------------------------------------------------------- #
# #19 empty-droplet barcode selection
# --------------------------------------------------------------------------- #
# data/raw_matrix: 10 barcodes, 3 GEX features + 1 antibody feature.
# GEX UMI totals: AAAA 500 (cell), CCCC 50 (cell), GGGG 9, TTTT 10, ACAC 100,
# AGAG 101, ATAT 40 (+300 ADT), CACA 55, CGCG 0 (+20 ADT), CTCT 1.
RAW_GEX_TOTALS = {"AAAA-1": 500, "CCCC-1": 50, "GGGG-1": 9, "TTTT-1": 10,
                  "ACAC-1": 100, "AGAG-1": 101, "ATAT-1": 40, "CACA-1": 55,
                  "CGCG-1": 0, "CTCT-1": 1}
CELLS = ["AAAA-1", "CCCC-1"]


def _empties_workdir(w, raw_col=True):
    raw = w.path("raw_feature_bc_matrix")
    raw.mkdir()
    for f in ["matrix.mtx", "barcodes.tsv", "features.tsv"]:
        sh(f"gzip -c {DATA / 'raw_matrix' / f} > {raw / (f + '.gz')}")
    with gzip.open(w.path("barcodes.tsv.gz"), "wt") as fh:
        fh.write("".join(c + "\n" for c in CELLS))
    for f in ["pileup.bam", "pileup.bam.bai", "sites.vcf.gz", "genome.fa", "genome.fa.fai"]:
        w.path(f).touch()
    row = dict(capture_id="cap1", platform="short", bam=w.path("pileup.bam"),
               barcodes=w.path("barcodes.tsv.gz"), raw_matrix=raw)
    cols = ["capture_id", "platform", "bam", "barcodes"] + (["raw_matrix"] if raw_col else [])
    w.write_captures([row], cols)


def read_barcodes(path):
    with gzip.open(path, "rt") as fh:
        return [ln.rstrip("\n") for ln in fh]


def test_empties_selection(w):
    import pandas as pd
    _empties_workdir(w)
    w.write_config({"params": {"empties": {"umi_window": [10, 100]}}})
    bc = w.out / "empties/selection/cap1/barcodes.tsv.gz"
    w.snakemake([bc])
    got = read_barcodes(bc)
    assert got == ["ACAC-1", "ATAT-1", "CACA-1", "TTTT-1"], got
    assert not set(got) & set(CELLS)                       # disjoint from cells
    assert all(10 <= RAW_GEX_TOTALS[b] <= 100 for b in got)  # inside the window
    s = pd.read_csv(w.out / "empties/selection/cap1/summary.csv").iloc[0]
    assert s["n_selected"] == 4 and s["n_cell_barcodes_in_window"] == 1
    assert s["umi_window_min"] == 10 and s["umi_window_max"] == 100
    assert s["total_umis_selected"] == 205 and s["umi_median"] == 47.5, s
    # deterministic: a re-run gives byte-identical outputs
    first = bc.read_bytes(), (w.out / "empties/selection/cap1/summary.csv").read_bytes()
    w.snakemake([bc, "--forcerun", "select_empty_barcodes"])
    assert first == (bc.read_bytes(), (w.out / "empties/selection/cap1/summary.csv").read_bytes())


def test_empties_not_requested_by_default(w):
    _empties_workdir(w)
    w.write_config()
    dry = w.snakemake(dry=True).stdout
    assert "select_empty_barcodes" not in dry and "empties/" not in dry


def test_empties_needs_raw_matrix_column(w):
    _empties_workdir(w, raw_col=False)
    w.write_config()
    res = w.snakemake([w.out / "empties/selection/cap1/barcodes.tsv.gz"], dry=True, check=False)
    assert res.returncode != 0 and "no 'raw_matrix' column" in res.stdout + res.stderr


# --------------------------------------------------------------------------- #
# #20 barcode-set dimension (cells | empties)
# --------------------------------------------------------------------------- #
def _soup_bam(w, cbs):
    """A BAM with one 50 bp read over chrT:100 per (barcode, base) pair. Reads
    carry UR as well as UB: cellsnp-lite's --UMItag Auto reads UR."""
    seq = ("ACGT" * 12 + "AC")
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrT\tLN:1000"]
    for i, (cb, base) in enumerate(cbs):
        sq = seq[:20] + base + seq[21:]
        lines.append("\t".join([f"r{i}", "0", "chrT", "80", "255", "50M", "*", "0",
                                 "0", sq, "I" * 50, f"CB:Z:{cb}",
                                 f"UB:Z:u{i}", f"UR:Z:u{i}"]))
    w.path("reads.sam").write_text("\n".join(lines) + "\n")
    sh(f"samtools view -b -o {w.path('pileup.bam')} {w.path('reads.sam')}"
       f" && samtools index {w.path('pileup.bam')}")


def test_barcode_sets_empties(w):
    _empties_workdir(w)
    w.path("pileup.bam").unlink()
    _soup_bam(w, [("AAAA-1", "A"), ("CCCC-1", "G"),       # cells
                  ("TTTT-1", "G"), ("CACA-1", "A"),       # empties (selected)
                  ("AGAG-1", "G")])                       # 101 UMIs: neither
    w.bgzip_vcf(DATA / "read_sites.vcf", "sites.vcf.gz")
    w.write_config({"barcode_sets": ["cells", "empties"]})
    w.snakemake()
    cells = w.out / "cellsnp/short/cap1"
    emp = w.out / "empties/cellsnp/short/cap1"
    # cells path unchanged; empties mirror it under empties/, nothing nested in cells
    assert (cells / "cellSNP.tag.AD.mtx").exists() and (emp / "cellSNP.tag.AD.mtx").exists()
    assert not any(p.is_dir() for p in cells.iterdir()), list(cells.iterdir())
    assert (w.logs / "empties/cellsnp/short/cap1.log").exists()
    selected = read_barcodes(w.out / "empties/selection/cap1/barcodes.tsv.gz")
    samples = (emp / "cellSNP.samples.tsv").read_text().split()
    assert samples == selected, (samples, selected)
    assert (cells / "cellSNP.samples.tsv").read_text().split() == CELLS
    assert mtx_total(emp / "cellSNP.tag.DP.mtx") == 2      # TTTT + CACA only
    assert mtx_total(emp / "cellSNP.tag.AD.mtx") == 1
    assert mtx_total(cells / "cellSNP.tag.DP.mtx") == 2


def test_barcode_sets_default_dag(w):
    _empties_workdir(w)
    w.write_config({"engines": ["cellsnp", "popscle", "souporcell"]})
    default = w.snakemake(dry=True).stdout
    assert "empties" not in default
    w.write_config({"engines": ["cellsnp", "popscle", "souporcell"],
                    "barcode_sets": ["cells", "empties"]})
    both = w.snakemake(dry=True).stdout
    assert "cellsnp_pileup_empties" in both and "select_empty_barcodes" in both
    # empties is cellsnp-only: no popscle / souporcell job touches it
    assert "empties/cellsnp/short/cap1/cellSNP.tag.AD.mtx" in both
    assert "empties/popscle" not in both and "empties/souporcell" not in both


def test_barcode_sets_validation(w):
    _empties_workdir(w)
    w.write_config({"barcode_sets": ["cells", "soup"]})
    res = w.snakemake(dry=True, check=False)
    assert res.returncode != 0
    w.write_config({"barcode_sets": ["empties"], "engines": ["popscle"]})
    res = w.snakemake(dry=True, check=False)
    assert res.returncode != 0 and "add 'cellsnp'" in res.stdout + res.stderr


# --------------------------------------------------------------------------- #
# #21 QC metrics for soup (empties) pileups
# --------------------------------------------------------------------------- #
OLD_METRIC_COLS = ["capture_id", "platform", "engine", "n_cells", "n_sites",
                   "n_sites_covered", "n_cells_covered", "total_depth", "total_alt",
                   "total_other", "alt_fraction", "mean_depth_per_covered_site"]


def test_qc_default_adds_only_barcode_set(w):
    import pandas as pd
    _reads_workdir(w)
    w.write_config({"qc": True})
    w.snakemake()
    for f in [w.out / "qc/short/cap1.metrics.csv", w.out / "qc/cohort_metrics.csv"]:
        m = pd.read_csv(f)
        expect = OLD_METRIC_COLS[:3] + ["barcode_set"] + OLD_METRIC_COLS[3:]
        assert list(m.columns) == expect, list(m.columns)
        assert m["barcode_set"].tolist() == ["cells"]
        r = m.iloc[0]
        assert (r["n_cells"], r["total_depth"], r["total_alt"]) == (2, 6, 3), r


def test_qc_empties_row(w):
    import pandas as pd
    _empties_workdir(w)
    w.path("pileup.bam").unlink()
    _soup_bam(w, [("AAAA-1", "A"), ("CCCC-1", "G"), ("TTTT-1", "G"),
                  ("CACA-1", "A"), ("AGAG-1", "G")])
    w.bgzip_vcf(DATA / "read_sites.vcf", "sites.vcf.gz")
    w.write_config({"qc": True, "barcode_sets": ["cells", "empties"]})
    w.snakemake()
    m = pd.read_csv(w.out / "qc/cohort_metrics.csv")
    assert m["barcode_set"].tolist() == ["cells", "empties"], m
    assert m["engine"].tolist() == ["cellsnp", "cellsnp"]
    cells, emp = m.iloc[0], m.iloc[1]
    assert pd.isna(cells["umis_per_barcode_median"])
    assert emp["n_cells"] == 4                 # selected empty-droplet barcodes
    assert emp["n_cells_covered"] == 2 and emp["total_depth"] == 2
    assert emp["total_alt"] == 1 and emp["alt_fraction"] == 0.5
    assert emp["umis_per_barcode_median"] == 47.5


# --------------------------------------------------------------------------- #
# #33 QC metrics when every engine of the run leaves a column blank
# --------------------------------------------------------------------------- #
METRICS_HEADER = ",".join(OLD_METRIC_COLS[:3] + ["barcode_set"] + OLD_METRIC_COLS[3:])
# vartrix's matrices as (site, cell, REF, ALT) entries on 3 sites x 2 cells:
# site 1 in cell 1 (REF 2, ALT 1), site 2 in cell 2 (REF 1, ALT 1), and a
# REF 0, ALT 0 line for site 3 in cell 1.
VARTRIX_3X2 = (3, 2, [(1, 1, 2, 1), (2, 2, 1, 1), (3, 1, 0, 0)])


def _engine_outputs_workdir(w, engine, vartrix=VARTRIX_3X2):
    """A capture whose `engine` outputs are already on disk, written after the
    rule inputs, so a run of the QC targets plans only the QC rules (the unit
    environment has neither vartrix nor popscle). popscle: 2 cells, 3 sites."""
    for f in ["pileup.bam", "pileup.bam.bai", "barcodes.tsv.gz", "sites.vcf.gz", "genome.fa"]:
        w.path(f).touch()
    w.write_captures([dict(capture_id="cap1", platform="short", bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])
    d = w.out / engine / "short/cap1"
    d.mkdir(parents=True)
    if engine == "souporcell":
        n_sites, n_cells, entries = vartrix
        for name, k in [("ref.mtx", 2), ("alt.mtx", 3)]:
            (d / name).write_text("%%MatrixMarket matrix coordinate real general\n"
                                  f"% written by sprs\n{n_sites} {n_cells} {len(entries)}\n"
                                  + "".join(f"{e[0]} {e[1]} {e[k]}\n" for e in entries))
        (d / "barcodes.tsv").write_text("".join(f"C{i}-1\n" for i in range(n_cells)))
        (d / "variants.vcf").write_text("##fileformat=VCFv4.2\n")
    else:
        with gzip.open(d / "pileup.cel.gz", "wt") as fh:
            fh.write("#DROPLET_ID\tBARCODE\tNUM.READ\tNUM.UMI\tNUM.UMIwSNP\tNUM.SNP\n"
                     "0\tC0-1\t5\t5\t2\t2\n1\tC1-1\t4\t4\t1\t1\n")
        with gzip.open(d / "pileup.var.gz", "wt") as fh:
            fh.write("#SNP_ID\tCHROM\tPOS\tREF\tALT\tAF\n"
                     + "".join(f"{i}\tchrT\t{100 + i}\tA\tG\t0.5\n" for i in range(3)))
    w.write_config({"engines": [engine], "qc": True})


def _single_engine_metrics(w, engine, **kw):
    """The lines of the capture's and the cohort's metrics CSV."""
    _engine_outputs_workdir(w, engine, **kw)
    w.snakemake([w.out / "qc/cohort_metrics.csv"])
    return [(w.out / f).read_text().splitlines()
            for f in ["qc/short/cap1.metrics.csv", "qc/cohort_metrics.csv"]]


def test_qc_souporcell_only(w):
    # Only cellsnp fills total_other, so it is blank in every row of the run.
    want = [METRICS_HEADER, "cap1,short,souporcell,cells,2,3,2,2,5,2,,0.4,2.5"]
    for lines in _single_engine_metrics(w, "souporcell"):
        assert lines == want, lines


def test_qc_popscle_only(w):
    # popscle fills n_cells and n_sites only.
    want = [METRICS_HEADER, "cap1,short,popscle,cells,2,3,,,,,,,"]
    for lines in _single_engine_metrics(w, "popscle"):
        assert lines == want, lines


def test_qc_souporcell_covered_union(w):
    # 4 sites x 4 cells, each entry in both matrices as vartrix writes them:
    # site 1 has REF only (in cell 1), site 2 ALT only (in cell 2), site 3 both
    # (in cell 3) and site 4 a REF 0, ALT 0 line (in cell 1); cell 4 has no
    # entry. Both CSVs must give 3 covered sites and 3 covered cells, so the
    # ALT-only site 2 and the ALT-only cell 2 count as covered, and site 4 and
    # cell 4 do not. The mean depth per covered site is 7 UMIs over 3 sites.
    vartrix = (4, 4, [(1, 1, 2, 0), (2, 2, 0, 3), (3, 3, 1, 1), (4, 1, 0, 0)])
    want = [METRICS_HEADER, "cap1,short,souporcell,cells,4,4,3,3,7,4,,0.571429,2.333333"]
    for lines in _single_engine_metrics(w, "souporcell", vartrix=vartrix):
        assert lines == want, lines


# --------------------------------------------------------------------------- #
# souporcell covered-variant scan (scripts/covered_variants.sh)
# --------------------------------------------------------------------------- #
# data/scan_reads.sam gives chrT these read depths (0 everywhere else):
#   100-104: 2 | 105: 0 | 106-108: 3 | 109: 4 | 110: 1 | 111-112: 2
# With min_cov 2 and max_cov 4, the in-range runs are 100-104, 106-108 and
# 111-112. A record at POS with a REF of length L is tested at depth positions
# POS-1 .. POS+L-2 and written once for each in-range run among them. Some
# records of data/scan_sites.vcf:
#   s_own_in (POS 100) is tested at 99, depth 0: dropped
#   s_before_in (101) is tested at 100, depth 2: kept
#   del_two_runs (104, 6 bases) is tested at 103-108, two runs: written twice
#   del_three_runs (104, 10 bases) is tested at 103-112, three runs: three times
#   s_at_min (105) is tested at 104, depth 2: kept
#   s_at_max (110) is tested at 109, depth 4: dropped
#   s_below_min (111) is tested at 110, depth 1: dropped
#   pos_one (1) is tested at no position, and chrU has no reads: both dropped
SCAN_KEPT = ["s_before_in", "del_one_run", "s_run_middle",
             "del_two_runs", "del_two_runs",
             "del_three_runs", "del_three_runs", "del_three_runs",
             "s_at_min", "gap_into_run", "ins", "mnv", "multi"]
SCAN_OUT = "souporcell/short/cap1/covered_variants.vcf"

# The rule's shell before scripts/covered_variants.sh (souporcell's whole-BAM
# pipe), with @BAM@, @VCF@, @LO@, @HI@, @BED@ and @OUT@ for its inputs.
OLD_SCAN = r"""
samtools depth -d 0 @BAM@ \
    | awk -v lo=@LO@ -v hi=@HI@ '{ if ($3 >= lo && $3 < hi) print $1"\t"$2"\t"($2+1)"\t"$3 }' \
    | bedtools merge -i - >@BED@
(
    bcftools view -h @VCF@ | grep -v '^##bcftools_'
    bedtools intersect -wa -a @VCF@ -b @BED@
) >@OUT@
"""


def _scan_workdir(w):
    sh(f"samtools view -b -o {w.path('pileup.bam')} {DATA / 'scan_reads.sam'}"
       f" && samtools index {w.path('pileup.bam')}")
    for f in ["barcodes.tsv.gz", "genome.fa"]:
        w.path(f).touch()
    w.write_captures([dict(capture_id="cap1", platform="short",
                           bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])


def _scan(w, sites, check=True):
    """Run souporcell_covered_variants on `sites` (min_cov 2, max_cov 4)."""
    w.write_config({"engines": ["souporcell"],
                    "params": {"souporcell": {"min_cov": 2, "max_cov": 4}}},
                   sites=sites)
    out = w.out / SCAN_OUT
    if out.exists():
        out.unlink()
    res = w.snakemake([out], check=check)
    return out, res


def _vcf_parts(path):
    lines = Path(path).read_text().splitlines()
    header = [ln for ln in lines if ln.startswith("#")]
    ids = [ln.split("\t")[2] for ln in lines if not ln.startswith("#")]
    return header, ids


def test_covered_variants_records(w):
    _scan_workdir(w)
    sites = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    out, _ = _scan(w, sites)
    header, ids = _vcf_parts(out)
    assert ids == SCAN_KEPT, ids
    assert not [h for h in header if h.startswith("##bcftools_")], header


def test_covered_variants_plain_vcf(w):
    _scan_workdir(w)
    sites = w.path("sites.vcf")
    shutil.copy(DATA / "scan_sites.vcf", sites)
    out, _ = _scan(w, sites)
    header, ids = _vcf_parts(out)
    assert ids == SCAN_KEPT, ids
    # htslib's header: PASS line added, the ##bcftools_ line dropped
    want = sh(f"bcftools view -h {sites} | grep -v '^##bcftools_'").stdout
    assert header == want.splitlines(), (header, want)
    assert '##FILTER=<ID=PASS,Description="All filters passed">' in header


def test_covered_variants_matches_old_pipe(w):
    if not shutil.which("bedtools"):
        raise Skip("bedtools is not on PATH")
    _scan_workdir(w)
    gz = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    plain = w.path("sites.vcf")
    shutil.copy(DATA / "scan_sites.vcf", plain)
    for sites in (gz, plain):
        want = w.path(sites.name + ".old_pipe.vcf")
        cmd = OLD_SCAN
        for k, v in [("@BAM@", w.path("pileup.bam")), ("@VCF@", sites),
                     ("@LO@", 2), ("@HI@", 4), ("@OUT@", want),
                     ("@BED@", w.path("depth_merged.bed"))]:
            cmd = cmd.replace(k, str(v))
        subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], check=True,
                       text=True, capture_output=True)
        out, _ = _scan(w, sites)
        assert out.read_bytes() == want.read_bytes(), (
            sites.name, out.read_text(), want.read_text())


def test_scan_container_default_and_override(w):
    # The scan runs in containers.samtools_depth, or in samtools 1.22 when the
    # config has no such key; split_bam_by_chromosome keeps containers.samtools.
    # A dry run with --use-singularity names the image each requested job would
    # pull. A stand-in `singularity` that only reports a version lets that dry
    # run work where singularity is not installed.
    _scan_workdir(w)
    w.path("sites.vcf.gz").touch()
    shim = w.path("bin")
    shim.mkdir()
    (shim / "singularity").write_text("#!/bin/sh\necho 'singularity version 3.8.0'\n")
    (shim / "singularity").chmod(0o755)
    env = dict(os.environ, PATH=str(shim) + os.pathsep + os.environ["PATH"])
    sing = ["--use-singularity", "--singularity-prefix", str(w.path("images"))]

    def images(target):
        res = w.snakemake([target], dry=True, extra=sing, env=env)
        return re.findall(r"Singularity image (\S+) will be pulled", res.stdout + res.stderr)

    scan = w.out / SCAN_OUT
    split = w.out / "popscle/short/cap1/split/chr1.bam"
    default = "docker://quay.io/biocontainers/samtools:1.22--h96c455f_0"
    shared = BASE_CONFIG["containers"]["samtools"]
    assert "samtools_depth" not in BASE_CONFIG["containers"]
    w.write_config({"engines": ["souporcell"]})
    assert images(scan) == [default], images(scan)
    assert images(split) == [shared], images(split)
    other = "docker://example.org/samtools:test"
    w.write_config({"engines": ["souporcell"],
                    "containers": {"samtools_depth": other}})
    assert images(scan) == [other], images(scan)
    assert images(split) == [shared], images(split)


def test_covered_variants_symbolic_alt_fails(w):
    _scan_workdir(w)
    sites = w.path("sites.vcf")
    shutil.copy(DATA / "scan_symbolic.vcf", sites)
    _, res = _scan(w, sites, check=False)
    assert res.returncode != 0, "the scan should refuse a symbolic ALT"
    log = (w.logs / "souporcell/short/cap1/covered_variants.log").read_text()
    assert "symbolic ALT or POS < 1" in log, log


# --------------------------------------------------------------------------- #
# The panel (rules qc_panel_axis and qc_panel_records)
# --------------------------------------------------------------------------- #
PANEL_OUTPUTS = ["panel_records.pileup.tsv.gz", "panel_samples.pileup.tsv", "panel.pileup.json"]
PANEL_RECORDS_HEADER = [
    "capture_id", "panel_record_idx", "chrom", "pos", "ref", "alt", "record_type",
    "is_multiallelic", "n_records_same_pos", "is_multirecord_pos", "n_records_same_allele",
    "cellsnp_loadable", "vartrix_scorable", "n_scan_pos", "n_samples", "n_samples_called",
    "n_samples_missing", "n_samples_other", "genotype_class", "private_panel_sample_idx",
    "genotype_status"]
PANEL_SAMPLES_HEADER = [
    "capture_id", "panel_sample_idx", "panel_sample", "n_gt_hom_ref", "n_gt_het",
    "n_gt_hom_alt", "n_gt_missing", "n_gt_half", "n_gt_other", "n_ds_filled", "n_gp_filled"]
# FAKE_PANEL's rows, every column written out (columns 7 on: record_type to
# genotype_status). Record 4 has two ALT, so neither engine takes it, and two of
# its samples name allele 2 (0/2, 1/2): other_genotype, one sample called.
# Record 10 has a missing call: incomplete. Records 2 and 3 share a position;
# 5 and 6 write one allele twice. Private samples: the one sample of three
# whose genotype differs from the other two.
FAKE_PANEL_TABLE = [
    [1, "chr1", 100, "A", "G", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 3, 0, 0, "polymorphic", "", ""],
    [2, "chr1", 200, "C", "G", "biallelic_snv", "false", 2, "true", 1, "true", "true", 1, 3, 3, 0, 0, "polymorphic", 1, ""],
    [3, "chr1", 200, "C", "T", "biallelic_snv", "false", 2, "true", 1, "true", "true", 1, 3, 3, 0, 0, "polymorphic", 2, ""],
    [4, "chr1", 300, "G", "A,T", "multiallelic", "true", 1, "false", 1, "false", "false", 1, 3, 1, 0, 2, "other_genotype", "", ""],
    [5, "chr1", 400, "T", "C", "biallelic_snv", "false", 2, "true", 2, "true", "true", 1, 3, 3, 0, 0, "polymorphic", 1, ""],
    [6, "chr1", 400, "T", "C", "biallelic_snv", "false", 2, "true", 2, "true", "true", 1, 3, 3, 0, 0, "polymorphic", 2, ""],
    [7, "chr1", 500, "A", "C", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 3, 0, 0, "all_hom_ref", "", ""],
    [8, "chr2", 100, "G", "A", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 3, 0, 0, "all_het", "", ""],
    [9, "chr2", 200, "C", "T", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 3, 0, 0, "all_hom_alt", "", ""],
    [10, "chr2", 300, "A", "G", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 2, 1, 0, "incomplete", "", ""],
    [11, "chr2", 400, "T", "A", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 3, 3, 0, 0, "polymorphic", 2, ""],
    [12, "chr2", 500, "GAT", "G", "indel", "false", 1, "false", 1, "false", "true", 3, 3, 3, 0, 0, "polymorphic", 1, ""],
]
# FAKE_SAMPLES' genotype counts over the twelve records: 0/0, 0/1, 1/1,
# missing, half, other; then filled DS and GP (the fake panel has GT only).
FAKE_SAMPLES_TABLE = [
    [1, "0101", 5, 6, 1, 0, 0, 0, 0, 0],
    [2, "0102", 4, 5, 1, 1, 0, 1, 0, 0],
    [3, "0103", 8, 1, 2, 0, 0, 1, 0, 0],
]


def _tsv(header, rows, capture="cap1"):
    return "".join("\t".join(str(x) for x in r) + "\n"
                   for r in [header] + [[capture] + r for r in rows])


def _config_path(w, *keys):
    """A path from w's written config, resolved against w's folder (a config
    may give it relative)."""
    value = yaml.safe_load(w.path("config.yaml").read_text())
    for k in keys:
        value = value[k]
    return w.root / value


def _panel_paths(w, capture="cap1", platform="short"):
    """The three panel files of a capture, under outs.qc (default <outs.root>/qc)
    of w's written config."""
    outs = yaml.safe_load(w.path("config.yaml").read_text())["outs"]
    d = w.root / (outs.get("qc") or Path(outs["root"]) / "qc") / platform / capture
    return [d / name for name in PANEL_OUTPUTS]


def _panel_text(paths):
    """(records table text, samples table text, the JSON record)."""
    with gzip.open(paths[0], "rt", newline="") as fh:
        records = fh.read()
    return records, paths[1].read_text(), json.loads(paths[2].read_text())


def _ran(res):
    return sorted(re.findall(r"^(?:local)?rule (\w+):", res.stdout + res.stderr, re.M))


def _sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def _bcftools_version():
    lines = sh("bcftools --version").stdout.splitlines()
    return lines[0].split()[1] + "+htslib-" + lines[1].split()[2]


def _site_type_counts(w, vcf):
    """check_site_types.sh's counts on `vcf`: {class: n}."""
    report = w.path("site_types.tsv")
    sh(f"bash {SCRIPTS / 'check_site_types.sh'} {vcf} warn cap1 {report}")
    r = read_tsv(report).iloc[0]
    return {"biallelic_snv": int(r["n_biallelic_snv"]), "multiallelic": int(r["n_multiallelic"]),
            "mnv": int(r["n_mnv"]), "indel": int(r["n_indel"]), "other": int(r["n_other"])}


def _column(records_text, name):
    i = PANEL_RECORDS_HEADER.index(name)
    return [ln.split("\t")[i] for ln in records_text.splitlines()[1:]]


def _type_counts(records_text):
    types = _column(records_text, "record_type")
    return {t: types.count(t) for t in ["biallelic_snv", "multiallelic", "mnv", "indel", "other"]}


def _panel_workdir(w, vcf_text):
    """One capture piled at a site VCF of `vcf_text`, with the panel tables on."""
    for f in ["pileup.bam", "barcodes.tsv.gz"]:
        w.path(f).touch()
    w.path("panel.vcf").write_text(vcf_text)
    w.bgzip_vcf(w.path("panel.vcf"), "sites.vcf.gz")
    w.write_captures([dict(capture_id="cap1", platform="short", bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])
    w.write_config({"qc": True})


def test_panel_records_fake_panel(w):
    fake_pileup(w)
    # On the finished tree a dry run plans the two panel rules once, beside the
    # metrics rules, the pileup tables, the run record and the empties set's
    # tables, and nothing that piles.
    plan, out = planned_rules(w)
    assert plan == {"all": 1, "capture_metrics": 1, "cohort_metrics": 1,
                    "collect_pileup_tables": 1, "qc_panel_axis": 1, "qc_panel_records": 1,
                    "qc_bam_header": 1, "qc_run_record": 1, "qc_row_map": 1,
                    "qc_row_map_empties": 1, "qc_empties_selection": 1}, out
    paths = _panel_paths(w)
    res = w.snakemake(paths)
    assert _ran(res) == ["qc_panel_axis", "qc_panel_records"], res.stdout + res.stderr
    records, samples, panel = _panel_text(paths)
    assert records == _tsv(PANEL_RECORDS_HEADER, FAKE_PANEL_TABLE), records
    assert samples == _tsv(PANEL_SAMPLES_HEADER, FAKE_SAMPLES_TABLE), samples
    # The digests, computed here from FAKE_PANEL and not by bcftools.
    sites = "".join(f"{c}\t{p}\t{r}\t{a}\n" for _, c, p, r, a, _ in FAKE_PANEL)
    lines = "".join(_vcf_line(i) + "\n" for i in range(1, len(FAKE_PANEL) + 1))
    assert panel == {
        "capture_id": "cap1", "n_records": 12, "n_samples": 3,
        "site_axis_sha256": _sha(sites), "panel_samples_sha256": _sha("0101\n0102\n0103\n"),
        "panel_records_sha256": _sha(lines), "bcftools_version": _bcftools_version(),
        "genotype_status": "", "info_tags": [], "format_tags": ["GT"],
        "ref_check_status": "checked", "n_records_ref_mismatch": 0}, panel
    # The JSON is written with sorted keys, two spaces of indent and a final \n.
    assert paths[2].read_text() == json.dumps(panel, sort_keys=True, indent=2) + "\n"
    # The record types are check_site_types.sh's.
    assert _type_counts(records) == _site_type_counts(w, _config_path(w, "deps", "sites_vcf"))
    # The temporary files are gone, and the tables pass the table check.
    left = sorted(p.name for p in paths[0].parent.iterdir())
    assert left == sorted(PANEL_OUTPUTS), left
    assert assert_qc_tables_pass(paths[0].parent) == 2
    # Byte-identical on a second run, and outside Snakemake on the same inputs.
    first = [p.read_bytes() for p in paths]
    time.sleep(1.1)
    res = w.snakemake(paths, extra=["--forcerun=qc_panel_axis", "--notemp"])
    assert [p.read_bytes() for p in paths] == first
    axis = [paths[0].parent / ("panel_axis." + n + ".txt") for n in ("records", "samples", "summary")]
    cli = w.path("cli")
    cli.mkdir()
    subprocess.run([sys.executable, str(SCRIPTS / "qc_panel_records.py"), "cap1"]
                   + [str(p) for p in axis] + [str(cli / n) for n in PANEL_OUTPUTS],
                   check=True, capture_output=True, text=True)
    assert [(cli / n).read_bytes() for n in PANEL_OUTPUTS] == first


def test_panel_records_digest_controls(w):
    # The negative controls of UNITS.md "Checks", and the REF check's cases.
    fake_pileup(w)
    paths = _panel_paths(w)
    w.snakemake(paths)
    base = _panel_text(paths)[2]

    genome_fa = _config_path(w, "ref", "souporcell", "genome_fasta")
    tries = iter(range(1, 100))

    def again(lines, samples=FAKE_SAMPLES, genome=genome_fa):
        """The panel's JSON record for a new site VCF of `lines` (and a genome)."""
        n = next(tries)
        src = w.path(f"control_{n}.vcf")
        src.write_text(_vcf_header().replace("\t".join(FAKE_SAMPLES), "\t".join(samples))
                       + "".join(ln + "\n" for ln in lines))
        vcf = w.bgzip_vcf(src, f"control_{n}.vcf.gz")
        write_fake_config(w, {"deps": {"sites_vcf": str(vcf)},
                              "ref": {"souporcell": {"genome_fasta": str(genome)}}})
        w.snakemake(paths, extra=["--forcerun=qc_panel_axis"])
        return _panel_text(paths)[2]

    lines = [_vcf_line(i) for i in range(1, len(FAKE_PANEL) + 1)]
    # One sample's genotypes replaced: only panel_records_sha256 changes.
    replaced = [ln.rsplit("\t", 1)[0] + "\t0/0" for ln in lines]
    rec = again(replaced)
    assert rec["panel_records_sha256"] != base["panel_records_sha256"]
    assert (rec["site_axis_sha256"], rec["panel_samples_sha256"]) == (
        base["site_axis_sha256"], base["panel_samples_sha256"])
    # Two sample columns swapped, with their genotypes: the samples digest and
    # the records digest change, the site axis does not.
    swapped = ["\t".join(f[:9] + [f[10], f[9], f[11]]) for f in (ln.split("\t") for ln in lines)]
    rec = again(swapped, samples=[FAKE_SAMPLES[1], FAKE_SAMPLES[0], FAKE_SAMPLES[2]])
    assert rec["panel_samples_sha256"] == _sha("0102\n0101\n0103\n") != base["panel_samples_sha256"]
    assert rec["panel_records_sha256"] != base["panel_records_sha256"]
    assert rec["site_axis_sha256"] == base["site_axis_sha256"]
    # Two records of one allele swapped (5 and 6, whose carriers differ): the
    # records digest sees it, the site axis cannot.
    twins = lines[:4] + [lines[5], lines[4]] + lines[6:]
    rec = again(twins)
    assert rec["panel_records_sha256"] != base["panel_records_sha256"]
    assert rec["site_axis_sha256"] == base["site_axis_sha256"]
    # One REF base changed in the genome: one mismatch, the VCF unchanged. The
    # fake genome has 60 bases a line, so chr1:100 (record 1, REF A) is base
    # 40 of chr1's second line.
    genome = genome_fa.read_text().splitlines(True)
    fai = Path(str(genome_fa) + ".fai").read_text()
    _, _, pos, ref, _, _ = FAKE_PANEL[0]
    line = list(genome[2])
    assert line[pos - 61] == ref
    line[pos - 61] = "T"
    genome2 = w.path("genome2.fa")
    genome2.write_text("".join(genome[:2] + ["".join(line)] + genome[3:]))
    w.path("genome2.fa.fai").write_text(fai)
    rec = again(lines, genome=genome2)
    assert (rec["ref_check_status"], rec["n_records_ref_mismatch"]) == ("checked", 1), rec
    assert rec["panel_records_sha256"] == base["panel_records_sha256"]
    # A genome without chr2: norm cannot check the VCF, and the job goes on.
    genome3 = w.path("genome3.fa")
    genome3.write_text("".join(ln for ln in genome[:genome.index(">chr2\n")]))
    w.path("genome3.fa.fai").write_text(fai.splitlines(True)[0])
    rec = again(lines, genome=genome3)
    assert (rec["ref_check_status"], rec["n_records_ref_mismatch"]) == ("check_failed", None), rec
    # No index beside the genome: the check is not run.
    rec = again(lines, genome=w.path("genome_without_fai.fa"))
    assert (rec["ref_check_status"], rec["n_records_ref_mismatch"]) == ("no_reference", None), rec


def test_panel_axis_stops_when_its_passes_disagree(w):
    # Negative control of the record-count guard in qc_panel_axis.sh: a
    # stand-in bcftools whose `view -H` drops the last record.
    src = w.path("panel.vcf")
    src.write_text(_vcf_header() + "".join(_vcf_line(i) + "\n" for i in range(1, 4)))
    vcf = w.bgzip_vcf(src, "sites.vcf.gz")
    shim = w.path("bin")
    shim.mkdir()
    (shim / "bcftools").write_text(
        "#!/bin/bash\n"
        f'if [[ "$1 $2" == "view -H" ]]; then {shutil.which("bcftools")} "$@" | sed \'$d\'\n'
        f'else exec {shutil.which("bcftools")} "$@"; fi\n')
    (shim / "bcftools").chmod(0o755)
    out = [str(w.path(n)) for n in ("records.txt", "samples.txt", "summary.txt")]
    cmd = ["bash", str(SCRIPTS / "qc_panel_axis.sh"), str(vcf)] + out
    assert subprocess.run(cmd, text=True, capture_output=True).returncode == 0
    res = subprocess.run(cmd, text=True, capture_output=True,
                         env=dict(os.environ, PATH=str(shim) + os.pathsep + os.environ["PATH"]))
    assert res.returncode != 0 and "the records pass read 2 records" in res.stderr, res.stderr


def test_panel_records_sites_only(w):
    # The somatic fixture has no sample column. Under non_snv: warn the engines
    # pile at it; under drop, at its biallelic-SNV subset, whose rows are then
    # the panel records. Its lower-case snv2 (c>t) is written in upper case.
    _somatic_workdir(w)
    # columns 3 to 13 (chrom to vartrix_scorable); then n_scan_pos, n_samples 0
    # and the genotype columns empty, with the status
    rows = {
        "snv1": ["chrT", 100, "A", "G", "biallelic_snv", "false", 1, "false", 1, "true", "true"],
        "snv2": ["chrT", 200, "C", "T", "biallelic_snv", "false", 1, "false", 1, "true", "true"],
        "ins1": ["chrT", 300, "G", "GTT", "indel", "false", 1, "false", 1, "false", "true"],
        "mnv1": ["chrT", 400, "AC", "GT", "mnv", "false", 1, "false", 1, "false", "true"],
        "snv3": ["chrT", 500, "T", "C", "biallelic_snv", "false", 1, "false", 1, "true", "true"],
    }
    scan = {"mnv1": 2}
    for mode, ids in [("warn", ["snv1", "snv2", "ins1", "mnv1", "snv3"]),
                      ("drop", ["snv1", "snv2", "snv3"])]:
        w.write_config({"panel_kind": "somatic", "somatic": {"non_snv": mode}, "qc": True})
        paths = _panel_paths(w)
        for p in paths:
            p.unlink(missing_ok=True)
        w.snakemake(paths)
        records, samples, panel = _panel_text(paths)
        want = [[i] + rows[r] + [scan.get(r, 1), 0, "", "", "", "", "", "no_genotypes_in_panel"]
                for i, r in enumerate(ids, 1)]
        assert records == _tsv(PANEL_RECORDS_HEADER, want), (mode, records)
        assert samples == _tsv(PANEL_SAMPLES_HEADER, []), (mode, samples)
        # the digest covers the file's own text, lower case included
        sites = "".join("\t".join(str(x) for x in rows[r][:4]) + "\n" for r in ids)
        assert panel["n_records"] == len(ids) and panel["n_samples"] == 0, panel
        assert panel["site_axis_sha256"] == _sha(sites.replace("C\tT", "c\tt")), (mode, panel)
        assert panel["panel_samples_sha256"] == _sha(""), panel
        assert panel["genotype_status"] == "no_genotypes_in_panel", panel
        assert panel["ref_check_status"] == "no_reference", panel   # genome.fa has no .fai
        assert assert_qc_tables_pass(paths[0].parent) == 2


# Edge cases of the allele rules and the tag counts: a sites file with two
# samples, one like a WGS donor (no DS or GP) and one like an array donor.
EDGE_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation R2">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">
##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	wgs1	0201
chr1	1	at_one	AC	A	.	PASS	.	GT:DS:GP	0/1:.:.	0|1:1:0,1,0
chr1	10	n_ref	N	A	.	PASS	.	GT:DS:GP	0/0:.:.	1|0:0.9:0.05,0.9,0.05
chr1	20	star	A	*	.	PASS	.	GT	0/1	0/0
chr1	30	sym	A	<DEL>	.	PASS	.	GT:DS:GP	0/1:.:.	0/0:0:1,0,0
chr1	40	no_alt	A	.	.	PASS	.	GT	0/0	0/0
chr1	50	lower	a	c	.	PASS	.	GT:DS:GP	1/1:.:.	1/1:2:0,0,1
chr1	60	alt_n	A	N	.	PASS	.	GT:DS:GP	./1:.:.	.|.:.:.,.,.
chr1	70	multi	AT	A,ATT	.	PASS	.	GT:DS:GP	1:.:.	0/2:1,0:.
"""
# Columns 7 on, as FAKE_PANEL_TABLE. A one-base N REF is an mnv by
# check_site_types.sh's rules; ALT *, <DEL> and . are other. cellsnp-lite loads
# a one-character REF and ALT whatever the character; vartrix needs ALT in
# ATGCatgc (or no ALT). Record 7 has a half call (./1) and a missing one;
# record 8 a haploid call (1) and one naming allele 2.
EDGE_TABLE = [
    [1, "chr1", 1, "AC", "A", "indel", "false", 1, "false", 1, "false", "true", 1, 2, 2, 0, 0, "all_het", "", ""],
    [2, "chr1", 10, "N", "A", "mnv", "false", 1, "false", 1, "true", "true", 1, 2, 2, 0, 0, "polymorphic", "", ""],
    [3, "chr1", 20, "A", "*", "other", "false", 1, "false", 1, "true", "false", 1, 2, 2, 0, 0, "polymorphic", "", ""],
    [4, "chr1", 30, "A", "<DEL>", "other", "false", 1, "false", 1, "false", "false", 1, 2, 2, 0, 0, "polymorphic", "", ""],
    [5, "chr1", 40, "A", ".", "other", "false", 1, "false", 1, "true", "true", 1, 2, 2, 0, 0, "all_hom_ref", "", ""],
    [6, "chr1", 50, "A", "C", "biallelic_snv", "false", 1, "false", 1, "true", "true", 1, 2, 2, 0, 0, "all_hom_alt", "", ""],
    [7, "chr1", 60, "A", "N", "mnv", "false", 1, "false", 1, "true", "false", 1, 2, 0, 2, 0, "incomplete", "", ""],
    [8, "chr1", 70, "AT", "A,ATT", "multiallelic", "true", 1, "false", 1, "false", "false", 2, 2, 0, 0, 2, "other_genotype", "", ""],
]
EDGE_SAMPLES_TABLE = [
    [1, "wgs1", 2, 3, 1, 0, 1, 1, 0, 0],
    [2, "0201", 3, 2, 1, 1, 0, 1, 5, 4],
]


def test_panel_records_edge_alleles_and_tags(w):
    _panel_workdir(w, EDGE_VCF)
    paths = _panel_paths(w)
    w.snakemake(paths)
    records, samples, panel = _panel_text(paths)
    assert records == _tsv(PANEL_RECORDS_HEADER, EDGE_TABLE), records
    assert samples == _tsv(PANEL_SAMPLES_HEADER, EDGE_SAMPLES_TABLE), samples
    assert (panel["info_tags"], panel["format_tags"]) == (["AF", "R2"], ["GT", "DS", "GP"]), panel
    assert panel["ref_check_status"] == "no_reference", panel     # no genome.fa here
    assert _type_counts(records) == _site_type_counts(w, _config_path(w, "deps", "sites_vcf"))
    assert assert_qc_tables_pass(paths[0].parent) == 2


# One sample: where every sample shares one genotype, the class states it, and
# with one sample that is the sample's own genotype on every called record.
# Record 4 has no GT in its FORMAT (bcftools prints "." for it).
ONE_SAMPLE_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	0301
chr1	10	hom_ref	A	G	.	PASS	.	GT	0/0
chr1	20	het	C	T	.	PASS	.	GT	0|1
chr1	30	hom_alt	G	A	.	PASS	.	GT	1/1
chr1	40	no_gt	T	C	.	PASS	.	DS	0.5
chr1	50	half	A	C	.	PASS	.	GT	./1
chr1	60	haploid	A	T	.	PASS	.	GT	1
"""
ONE_SAMPLE_CLASSES = [  # n_samples_called, _missing, _other, genotype_class
    [1, 0, 0, "all_hom_ref"], [1, 0, 0, "all_het"], [1, 0, 0, "all_hom_alt"],
    [0, 1, 0, "incomplete"], [0, 1, 0, "incomplete"], [0, 0, 1, "other_genotype"]]
# Three samples, one of them alone: a lone 1/1 among 0/0, a lone 0/0 among 1/1,
# a lone 0/0 among two 0/1 written in other phases, and a missing call.
LONE_SAMPLE_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	s1	s2	s3
chr1	10	lone_alt	A	G	.	PASS	.	GT	0/0	0/0	1/1
chr1	20	lone_ref	C	T	.	PASS	.	GT	1/1	0/0	1/1
chr1	30	lone_phase	G	A	.	PASS	.	GT	0|1	1/0	0/0
chr1	40	lone_missing	T	C	.	PASS	.	GT	0/0	0/0	./.
"""
LONE_SAMPLE_CLASSES = [  # as ONE_SAMPLE_CLASSES, then private_panel_sample_idx
    [3, 0, 0, "polymorphic", 3], [3, 0, 0, "polymorphic", 2],
    [3, 0, 0, "polymorphic", 3], [2, 1, 0, "incomplete", ""]]


def test_panel_records_one_sample_and_lone_samples(w):
    i = PANEL_RECORDS_HEADER.index("n_samples")
    for vcf, want, samples in [
            (ONE_SAMPLE_VCF, [c + [""] for c in ONE_SAMPLE_CLASSES], [[1, "0301", 1, 1, 1, 1, 1, 1, 1, 0]]),
            (LONE_SAMPLE_VCF, LONE_SAMPLE_CLASSES, [[1, "s1", 2, 1, 1, 0, 0, 0, 0, 0],
                                                    [2, "s2", 3, 1, 0, 0, 0, 0, 0, 0],
                                                    [3, "s3", 1, 0, 2, 1, 0, 0, 0, 0]])]:
        _panel_workdir(w, vcf)
        paths = _panel_paths(w)
        for p in paths:
            p.unlink(missing_ok=True)
        w.snakemake(paths)
        records, samples_text, _ = _panel_text(paths)
        rows = [ln.split("\t") for ln in records.splitlines()[1:]]
        got = [[int(r[i])] + [int(x) for x in r[i + 1:i + 4]] + [r[i + 4]]
               + [int(r[i + 5]) if r[i + 5] else ""] for r in rows]
        k = len(samples)
        assert got == [[k] + c for c in want], (got, want)
        assert samples_text == _tsv(PANEL_SAMPLES_HEADER, samples), samples_text
        assert assert_qc_tables_pass(paths[0].parent) == 2


def test_panel_records_scan_positions(w):
    # n_scan_pos against the scan itself: a stand-in samtools on PATH keeps the
    # BED of the positions covered_variants.sh reads depth at (one line per
    # record with a tested position, in record order), then runs samtools.
    _scan_workdir(w)
    sites = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    bed = w.path("tested.bed")
    shim = w.path("bin")
    shim.mkdir()
    (shim / "samtools").write_text(
        '#!/bin/sh\nprev=\nfor a in "$@"; do\n'
        f'    if [ "$prev" = -b ]; then cp "$a" {bed}; fi\n'
        '    prev=$a\ndone\n'
        f'exec {shutil.which("samtools")} "$@"\n')
    (shim / "samtools").chmod(0o755)
    env = dict(os.environ, PATH=str(shim) + os.pathsep + os.environ["PATH"])
    w.write_config({"engines": ["souporcell"], "qc": True,
                    "params": {"souporcell": {"min_cov": 2, "max_cov": 4}}}, sites=sites)
    w.snakemake([w.out / SCAN_OUT] + _panel_paths(w), env=env)
    tested = [int(e) - int(s) for _, s, e in (ln.split("\t") for ln in bed.read_text().splitlines())]
    n_scan = [int(n) for n in _column(_panel_text(_panel_paths(w))[0], "n_scan_pos")]
    assert len(n_scan) == 16 and n_scan[0] == 0, n_scan   # pos_one: POS 1, one base
    assert [n for n in n_scan if n] == tested, (n_scan, tested)


def test_panel_records_cellsnp_loads(w):
    # cellsnp-lite itself (1.2.2 in the unit environment) lists the records it
    # skips with --printSkipSNPs, passed through platform_args here only. The
    # records it loads are those cellsnp_loadable marks, on the fake panel and
    # on the edge cases.
    fake_pileup(w)
    w.path("edge.vcf").write_text(EDGE_VCF)
    edge = w.bgzip_vcf(w.path("edge.vcf"), "edge.vcf.gz")
    target = _config_path(w, "outs", "root") / "cellsnp/short/cap1/cellSNP.tag.AD.mtx"
    for sites in [_config_path(w, "deps", "sites_vcf"), edge]:
        write_fake_config(w, {"deps": {"sites_vcf": str(sites)},
                              "params": {"cellsnp_lite": {"platform_args": {"short": "--printSkipSNPs"}}}})
        w.snakemake([target], extra=["--forcerun=cellsnp_pileup"])
        log = (_config_path(w, "outs", "logs") / "cellsnp/short/cap1.log").read_text()
        skipped = sorted(int(n) for n in re.findall(r"skip No\.(\d+) SNP", log))
        loaded = int(re.search(r"fetching (\d+) candidate variants", log).group(1))
        w.snakemake(_panel_paths(w), extra=["--forcerun=qc_panel_axis"])
        records = _panel_text(_panel_paths(w))[0]
        loadable = _column(records, "cellsnp_loadable")
        assert skipped == [i for i, x in enumerate(loadable, 1) if x == "false"], (sites.name, skipped, log)
        assert loaded == loadable.count("true"), (sites.name, loaded)
    assert skipped == [1, 4, 8], skipped     # the edge cases: REF of two bases, <DEL>, two ALT


# --------------------------------------------------------------------------- #
# The depth the scan judged (qc_scan_depth): rules souporcell_scan_depth and
# souporcell_scan_depth_table, scripts/scan_depth.sh and scan_depth_table.py
# --------------------------------------------------------------------------- #
SCAN_DEPTH_RULES = ["souporcell_scan_depth", "souporcell_scan_depth_table"]
SCAN_DEPTH_OUTPUTS = ["panel_records.pileup.scan.depth.txt.gz",
                      "panel_records.pileup.scan.tsv.gz", "panel_records.pileup.scan.json"]
SCAN_DEPTH_COLUMNS = [
    "scan_pos_first", "n_scan_pos_reported", "n_reads_scan_first",
    "n_reads_scan_min", "n_reads_scan_max", "n_scan_pos_in_range", "n_scan_runs",
    "n_own_pos", "n_own_pos_reported", "n_reads_own_min", "n_reads_own_max",
    "n_own_pos_in_range"]
# The table's row for each record of data/scan_sites.vcf, written by hand from
# the depths above SCAN_KEPT (min_cov 2, max_cov 4; 105 and 113 have no read).
# A record is tested at POS-1 .. POS+len(REF)-2 and has its own bases at
# POS .. POS+len(REF)-1. None is an empty value. pos_one (tested at no
# position, no read at its own base 1) and other_contig (chrU has no read) have
# no row.
SCAN_DEPTH = {
    # tested at 99, no read there: dropped; its own base 100 has 2 reads
    "s_own_in": (99, 0, None, None, None, 0, 0, 1, 1, 2, 2, 1),
    # a SNV kept: 2 reads at 100
    "s_before_in": (100, 1, 2, 2, 2, 1, 1, 1, 1, 2, 2, 1),
    # at POS 101 too, and tested at 100 as well
    "del_one_run": (100, 3, 2, 2, 2, 3, 1, 3, 3, 2, 2, 3),
    "s_run_middle": (102, 1, 2, 2, 2, 1, 1, 1, 1, 2, 2, 1),
    # 103-104 and 106-108 in range, 105 not reported: written twice
    "del_two_runs": (103, 5, 2, 2, 3, 5, 2, 6, 5, 2, 4, 4),
    "del_three_runs": (103, 9, 2, 1, 4, 7, 3, 10, 8, 1, 4, 6),
    # kept at 104; its own base 105 has no read
    "s_at_min": (104, 1, 2, 2, 2, 1, 1, 1, 0, None, None, 0),
    "s_gap": (105, 0, None, None, None, 0, 0, 1, 1, 3, 3, 1),
    # the first tested position has no read, the second keeps it
    "gap_into_run": (105, 1, None, 3, 3, 1, 1, 2, 2, 3, 3, 2),
    "ins": (106, 1, 3, 3, 3, 1, 1, 1, 1, 3, 3, 1),
    # kept at 108; its own bases hold 4 and 1 reads, both out of range
    "mnv": (108, 2, 3, 3, 4, 1, 1, 2, 2, 1, 4, 0),
    # 4 reads at 109, not below max_cov 4: dropped
    "s_at_max": (109, 1, 4, 4, 4, 0, 0, 1, 1, 1, 1, 0),
    "s_below_min": (110, 1, 1, 1, 1, 0, 0, 1, 1, 2, 2, 1),
    "multi": (111, 1, 2, 2, 2, 1, 1, 1, 1, 2, 2, 1),
}
VARIANTS = "souporcell/short/cap1/variants.vcf"


def _scan_paths(w, capture="cap1", platform="short"):
    """The scan-depth files of a capture (SCAN_DEPTH_OUTPUTS), under outs.qc
    (default <outs.root>/qc) of w's written config."""
    outs = yaml.safe_load(w.path("config.yaml").read_text())["outs"]
    d = w.root / (outs.get("qc") or Path(outs["root"]) / "qc") / platform / capture
    return [d / name for name in SCAN_DEPTH_OUTPUTS]


def _scan_depth_run(w, sites, min_cov=2, max_cov=4, extra=()):
    """The scan on `sites`, its output copied to variants.vcf as vartrix's rule
    copies it (vartrix is not among the unit tools), then the two scan-depth
    rules alone. Returns the table and the JSON."""
    w.write_config({"engines": ["souporcell"], "qc_scan_depth": True,
                    "params": {"souporcell": {"min_cov": min_cov, "max_cov": max_cov}}},
                   sites=sites)
    scan = _config_path(w, "outs", "root") / SCAN_OUT
    w.snakemake([scan])
    shutil.copy(scan, _config_path(w, "outs", "root") / VARIANTS)
    _scan_depth_rules(w, extra)
    return _scan_paths(w)[1:]


def _scan_depth_rules(w, extra=()):
    # targets first: --allowed-rules takes every word after it
    return w.snakemake(extra=[str(p) for p in _scan_paths(w)[1:]] + list(extra)
                       + ["--allowed-rules"] + SCAN_DEPTH_RULES)


def _scan_depth_rows(table, vcf):
    """{record ID: (SCAN_DEPTH_COLUMNS values, None for empty)} in table order."""
    t = qc_io.read_table(table)
    _, panel_ids = _vcf_parts(vcf)
    ids = [panel_ids[i - 1] for i in t["panel_record_idx"]]
    rows = t[SCAN_DEPTH_COLUMNS].astype(object).where(t[SCAN_DEPTH_COLUMNS].notna(), None)
    return t, {rid: tuple(None if v is None else int(v) for v in row)
               for rid, row in zip(ids, rows.itertuples(index=False))}


def test_scan_depth_table_on_scan_fixture(w):
    _scan_workdir(w)
    sites = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    table, check = _scan_depth_run(w, sites)
    assert_qc_tables_pass(table)
    t, rows = _scan_depth_rows(table, DATA / "scan_sites.vcf")
    assert list(rows) == list(SCAN_DEPTH), list(rows)     # panel order
    for rid, want in SCAN_DEPTH.items():
        assert rows[rid] == want, (rid, rows[rid], want)
    assert (t["capture_id"] == "cap1").all()
    assert t[["chrom", "pos", "ref", "alt"]].iloc[4].tolist() == ["chrT", 104, "ACGTCA", "A"]
    # n_scan_runs is the multiplicity the covered-variant tests pin (SCAN_KEPT)
    _, panel_ids = _vcf_parts(DATA / "scan_sites.vcf")
    runs = {rid: row[6] for rid, row in rows.items()}
    assert {r: runs.get(r, 0) for r in panel_ids} == {r: SCAN_KEPT.count(r) for r in panel_ids}
    text = check.read_text()
    rec = json.loads(text)
    assert text == json.dumps(rec, indent=2, sort_keys=True) + "\n" and str(w.root) not in text
    assert rec["self_check"] == {"compared_on": "whole record lines", "equal": True,
                                 "first_mismatches": [], "n_records_expected": len(SCAN_KEPT),
                                 "n_records_found": len(SCAN_KEPT)}, rec
    assert (rec["capture_id"], rec["n_panel_records"], rec["n_records_not_testable"],
            rec["n_records_with_row"], rec["unit"]) == ("cap1", 16, 0, 14, "reads"), rec
    assert rec["scan_depth_pass"] == {
        "max_cov": 4, "min_cov": 2,
        "samtools_version": sh("samtools --version").stdout.split()[1]}, rec
    assert rec["scan"] == {"n_records_kept": 10, "n_records_written_more_than_once": 2}, rec
    # The own-base rule drops s_at_min and mnv, and keeps s_own_in, s_gap and
    # s_below_min, which the scan drops.
    assert rec["own_base_rule"] == {"n_records_kept": 11, "n_records_kept_now_dropped": 2,
                                    "n_records_dropped_now_kept": 3}, rec
    # n_scan_pos, the denominator of the scan columns, is in the panel-record
    # table at the same key: len(REF) for every record with a row here (none is
    # at POS 1), and 0 for pos_one, which has no row.
    w.write_config({"engines": ["souporcell"], "qc": True}, sites=sites)
    w.snakemake(_panel_paths(w))
    n_scan = [int(n) for n in _column(_panel_text(_panel_paths(w))[0], "n_scan_pos")]
    assert n_scan[0] == 0 and "pos_one" not in rows, n_scan
    for idx, row in zip(t["panel_record_idx"], rows.values()):
        assert n_scan[idx - 1] == row[7] >= row[1] and row[5] <= row[7], (idx, n_scan[idx - 1], row)


def test_scan_depth_self_check_records_a_mismatch(w):
    _scan_workdir(w)
    sites = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    table, check = _scan_depth_run(w, sites)
    variants = _config_path(w, "outs", "root") / VARIANTS
    lines = variants.read_text().splitlines(True)
    rerun = ["--forcerun", "souporcell_scan_depth_table"]
    # Drop the second copy of del_two_runs (row 5 of the records): the job still
    # ends without error, and the JSON records where the lists part.
    i = [n for n, ln in enumerate(lines) if "\tdel_two_runs\t" in ln][1]
    variants.write_text("".join(lines[:i] + lines[i + 1:]))
    _scan_depth_rules(w, rerun)
    sc = json.loads(check.read_text())["self_check"]
    assert not sc["equal"] and (sc["n_records_expected"], sc["n_records_found"]) == (13, 12), sc
    assert len(sc["first_mismatches"]) == 5, sc
    assert sc["first_mismatches"][0] == {"variants_row": 5, "expected": "chrT:104:ACGTCA:A",
                                         "found": "chrT:104:ACGTCAGTAC:A",
                                         "differs_in": ["ID", "REF"]}, sc
    # A change outside the four allele columns is a mismatch too: the
    # comparison is on whole record lines, and the JSON names the field.
    variants.write_text("".join(lines).replace("\tins\tA\tAGGG\t.\t", "\tins\tA\tAGGG\t50\t"))
    _scan_depth_rules(w, rerun)
    sc = json.loads(check.read_text())["self_check"]
    assert not sc["equal"] and sc["first_mismatches"] == [
        {"variants_row": 11, "expected": "chrT:107:A:AGGG", "found": "chrT:107:A:AGGG",
         "differs_in": ["QUAL"]}], sc
    # A short line more is recorded too, not raised on.
    variants.write_text("".join(lines) + "chrT\t999\n")
    _scan_depth_rules(w, rerun)
    sc = json.loads(check.read_text())["self_check"]
    assert sc["first_mismatches"] == [
        {"variants_row": 14, "expected": "", "found": "chrT:999::", "differs_in": ["line"]}], sc


def test_scan_depth_records_what_the_scan_cannot_test(w):
    # The scan stops on a symbolic first ALT and on POS < 1. A tree piled before
    # the scan was replaced may hold them (the old pipe sized a symbolic record
    # from INFO END=). The depth pass gives them no row, counts them, and ends
    # without error; the self-check records the difference that follows.
    _scan_workdir(w)
    sites = w.bgzip_vcf(DATA / "scan_sites.vcf", "sites.vcf.gz")
    _scan_depth_run(w, sites)
    text = (DATA / "scan_sites.vcf").read_text().splitlines(True)
    head = [ln for ln in text if ln.startswith("#")]
    body = [ln for ln in text if not ln.startswith("#")]
    sym = "chrT\t101\tsym\tA\t<DEL>\t.\t.\tEND=103\n"
    pos0 = "chrT\t0\tpos_zero\tA\tG\t.\t.\t.\n"
    w.path("old.vcf").write_text("".join(head + [pos0] + body[:3] + [sym] + body[3:]))
    w.write_config({"engines": ["souporcell"], "qc_scan_depth": True,
                    "params": {"souporcell": {"min_cov": 2, "max_cov": 4}}},
                   sites=w.path("old.vcf"))
    variants = _config_path(w, "outs", "root") / VARIANTS
    kept = variants.read_text().splitlines(True)
    i = [n for n, ln in enumerate(kept) if "\tdel_one_run\t" in ln][0]
    variants.write_text("".join(kept[:i] + [sym] + kept[i:]))   # as the old pipe wrote it
    _scan_depth_rules(w, ["--forcerun", "souporcell_scan_depth"])
    depth, table, check = _scan_paths(w)
    log = _config_path(w, "outs", "logs") / "qc/short/cap1/scan_depth.log"
    assert "records the scan cannot test" in log.read_text(), log.read_text()
    assert_qc_tables_pass(table)
    t, rows = _scan_depth_rows(table, w.path("old.vcf"))
    assert rows == SCAN_DEPTH, rows      # the same rows, under their new panel_record_idx
    assert t["panel_record_idx"].iloc[:3].tolist() == [3, 4, 6], t["panel_record_idx"]
    rec = json.loads(check.read_text())
    assert (rec["n_panel_records"], rec["n_records_not_testable"], rec["n_records_with_row"]) == (
        18, 2, 14), rec
    sc = rec["self_check"]
    assert not sc["equal"] and (sc["n_records_expected"], sc["n_records_found"]) == (13, 14), sc
    assert sc["first_mismatches"][0] == {"variants_row": 2, "expected": "chrT:101:ACG:A",
                                         "found": "chrT:101:A:<DEL>",
                                         "differs_in": ["ID", "REF", "ALT", "INFO"]}, sc
    with gzip.open(depth, "rt") as fh:
        meta = [next(fh) for _ in range(5)]
    assert meta[3:] == ["#n_panel_records\t18\n", "#n_records_not_testable\t2\n"], meta


# A splice gap (N) over 202-204, a deletion (D) over 302-303, and the only read
# at 400-402 flagged duplicate (1024), which samtools depth skips.
SCAN_GAP_SAM = (
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrT\tLN:1000\n"
    "g1\t0\tchrT\t200\t60\t2M3N2M\t*\t0\t0\tACGT\tIIII\n"
    "g2\t0\tchrT\t300\t60\t2M2D2M\t*\t0\t0\tACGT\tIIII\n"
    "x1\t1024\tchrT\t400\t60\t3M\t*\t0\t0\tACG\tIII\n")
SCAN_GAP_VCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrT,length=1000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chrT\t204\tin_skip\tA\tG\t.\t.\t.\n"     # tested at 203, inside the splice gap
    "chrT\t250\tno_read\tA\tG\t.\t.\t.\n"     # no read spans 249 or 250
    "chrT\t303\tin_del\tA\tG\t.\t.\t.\n"      # tested at 302, inside the deletion
    "chrT\t401\tdup_only\tA\tG\t.\t.\t.\n")   # only a duplicate-flagged read


def test_scan_depth_gap_against_no_read(w):
    w.path("gap.sam").write_text(SCAN_GAP_SAM)
    sh(f"samtools view -b -o {w.path('pileup.bam')} {w.path('gap.sam')}"
       f" && samtools index {w.path('pileup.bam')}")
    for f in ["barcodes.tsv.gz", "genome.fa"]:
        w.path(f).touch()
    w.write_captures([dict(capture_id="cap1", platform="short", bam=w.path("pileup.bam"),
                           barcodes=w.path("barcodes.tsv.gz"))],
                     ["capture_id", "platform", "bam", "barcodes"])
    sites = w.path("sites.vcf")
    sites.write_text(SCAN_GAP_VCF)
    # With min_cov 0 a position that only a gap spans (depth 0) is in range and
    # the scan keeps the record; a position no read spans is never in range.
    table, check = _scan_depth_run(w, sites, min_cov=0, max_cov=4)
    assert_qc_tables_pass(table)
    _, rows = _scan_depth_rows(table, sites)
    gap = (1, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1)
    assert rows == {"in_skip": (203,) + gap, "in_del": (302,) + gap}, rows
    assert _vcf_parts(_config_path(w, "outs", "root") / VARIANTS)[1] == ["in_skip", "in_del"]
    rec = json.loads(check.read_text())
    assert rec["self_check"]["equal"] and rec["n_records_with_row"] == 2, rec


def test_scan_depth_planned_with_switch_and_souporcell(w):
    # (test_finished_tree_plans_only_qc_rules covers both values of skip_remap)
    fake_pileup(w)
    cases = [({}, False),
             ({"qc_scan_depth": True}, True),
             ({"qc_scan_depth": True, "engines": ["cellsnp", "popscle"]}, False)]
    for overrides, planned in cases:
        write_fake_config(w, overrides)
        plan, out = planned_rules(w)
        want = {r: 1 if planned else None for r in SCAN_DEPTH_RULES}
        assert {r: plan.get(r) for r in SCAN_DEPTH_RULES} == want, (overrides, out)
        assert not set(plan) - QC_ALLOWED_RULES, (overrides, out)
    # The three files go under outs.qc when it is set.
    write_fake_config(w, {"qc_scan_depth": True, "outs": {"qc": "elsewhere/qc"}})
    _, out = planned_rules(w)
    for name in SCAN_DEPTH_OUTPUTS:
        assert "elsewhere/qc/short/cap1/" + name in out, (name, out)
    # On the fabricated tree (a BAM without reads) both rules run: a table of
    # no row, and a self-check that fails without failing the job.
    write_fake_config(w, {"qc_scan_depth": True})
    _scan_depth_rules(w)
    _, table, check = _scan_paths(w)
    assert_qc_tables_pass(table)
    assert len(qc_io.read_table(table)) == 0
    rec = json.loads(check.read_text())
    assert (rec["n_panel_records"], rec["n_records_with_row"]) == (len(FAKE_PANEL), 0), rec
    sc = rec["self_check"]
    assert not sc["equal"] and (sc["n_records_expected"], sc["n_records_found"]) == (
        0, len(FAKE_SCAN_RECORDS)), sc


def test_scan_depth_reads_what_the_scan_reads(w):
    # The BAM, site VCF, min_cov, max_cov and image of souporcell_scan_depth are
    # those of the capture's souporcell_covered_variants job, with and without
    # the remap and for a somatic panel cut to its biallelic SNVs.
    fake_pileup(w)
    cmd = re.compile(r"bash \S+/scripts/(covered_variants|scan_depth)\.sh"
                     r"\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s")
    seen = {}
    for name in ["skip_remap", "remap", "somatic"]:
        _write_variant(w, name)
        cfg = yaml.safe_load(w.path("config.yaml").read_text())
        cfg["qc_scan_depth"] = True
        w.path("config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
        res = w.snakemake(dry=True, extra=["--forcerun", "souporcell_covered_variants",
                                           "souporcell_scan_depth"])
        text = re.sub(r"\\\n\s*", " ", res.stdout)
        args = {}
        for m in cmd.finditer(text):
            args.setdefault(m.group(1), set()).add(m.groups()[1:])
        assert len(args.get("scan_depth", ())) == 1, (name, args)
        assert args["scan_depth"] == args["covered_variants"], (name, args)
        seen[name] = next(iter(args["scan_depth"]))
    sheet = pd.read_csv(w.path("captures.csv"), dtype=str).set_index("capture_id")
    assert seen["skip_remap"][0] == sheet.loc["cap1", "bam"], seen   # as the sheet writes it
    assert seen["remap"][0].endswith("souporcell/short/cap1/remap/minimap_tagged_sorted.bam"), seen
    assert seen["somatic"][1].endswith("sites/cap1/biallelic_snv.vcf.gz"), seen
    for override in [{}, {"containers": {"samtools_depth": "docker://example.org/samtools:test"}}]:
        write_fake_config(w, override)
        _, images = snakemake_rules(w)
        assert images["souporcell_scan_depth"] == images["souporcell_covered_variants"], images


# --------------------------------------------------------------------------- #
# The run record (rules qc_bam_header and qc_run_record)
# --------------------------------------------------------------------------- #
UNAVAILABLE = "unavailable_in_source_run"
RUN_RECORD_RULES = ["collect_pileup_tables", "qc_bam_header", "qc_empties_selection",
                    "qc_panel_axis", "qc_panel_records", "qc_row_map", "qc_row_map_empties",
                    "qc_run_record"]


def _run_json(w, capture="cap1", platform="short"):
    return _panel_paths(w, capture, platform)[0].parent / "run.json"


def _record(w, extra=()):
    """Run the run record and the QC rules it needs on w's tree, no other rule
    (the target first, since --allowed-rules takes every word after it);
    (record, the rules that ran)."""
    res = w.snakemake(extra=[str(_run_json(w)), *extra, "--allowed-rules", *RUN_RECORD_RULES])
    return json.loads(_run_json(w).read_text()), _ran(res)


def _capture_file(w, column, capture="cap1"):
    """A capture's file as captures.csv gives it, resolved against w's folder."""
    caps = pd.read_csv(w.path("captures.csv"), dtype=str).set_index("capture_id")
    return w.root / caps.loc[capture, column]


def _rewrite_input(path, write):
    """Write a new file at `path` (a link is replaced by a file), newer than
    the outputs made from it."""
    path = Path(path)
    if path.is_symlink():
        path.unlink()
    write(path)


def _file_bytes(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        return fh.read()


def _file_sha(path):
    return hashlib.sha256(_file_bytes(path)).hexdigest()


def _compare_golden():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "compare_golden", REPO / ".tests/integration/compare_golden.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_run_record_fake_tree(w):
    dirs = fake_pileup(w)
    rec, ran = _record(w)
    assert ran == RUN_RECORD_RULES, ran     # both barcode sets: both row maps
    assert sorted(rec) == ["capture_id", "collector", "module", "platform", "products",
                           "qc_files", "run_id", "tables", "units_version"], sorted(rec)
    assert (rec["module"], rec["units_version"], rec["capture_id"], rec["platform"]) == (
        "sc_pileup", 1, "cap1", "short")
    assert re.fullmatch(r"[0-9a-f]{16}", rec["run_id"]), rec["run_id"]
    # The collector: the config as resolved, written as configured.
    col = rec["collector"]
    assert re.fullmatch(r"[0-9a-f]{40}|unavailable", col["git_commit"]), col["git_commit"]
    assert col["git_dirty"] in (True, False) or col["git_dirty"].startswith("unavailable: ")
    assert col["consumer_commit"] == "not_supplied"
    cfg = col["config"]
    assert cfg["engines"] == ["cellsnp", "popscle", "souporcell"], cfg
    assert cfg["barcode_sets"] == ["cells", "empties"] and cfg["panel_kind"] == "germline"
    assert cfg["inputs"]["sites_vcf"] == str(yaml.safe_load(
        w.path("config.yaml").read_text())["deps"]["sites_vcf"]), cfg["inputs"]
    assert cfg["parameters"]["cellsnp"]["bam"] == "capture_bam"
    assert cfg["parameters"]["souporcell"]["min_cov"] == 2
    assert cfg["parameters"]["empties"]["umi_window"] == FAKE_UMI_WINDOW
    assert cfg["containers"]["cellsnp"] == BASE_CONFIG["containers"]["cellsnp"]
    # The panel: copied from panel.pileup.json, with its header's and its
    # records' contig order.
    panel_json = json.loads(_panel_paths(w)[2].read_text())
    pan = rec["products"]["panel"]
    for k in ["n_records", "n_samples", "site_axis_sha256", "panel_samples_sha256",
              "panel_records_sha256", "bcftools_version"]:
        assert pan[k] == panel_json[k], k
    assert pan["panel_records_source"] == "rebuilt"
    assert pan["record_contig_order"] == ["chr1", "chr2"] and pan["contigs_in_one_block_each"]
    assert pan["n_vcf_header_contigs"] == 2
    assert pan["vcf_header_contig_list_sha256"] == _sha("chr1\nchr2\n")
    assert pan["n_records_cellsnp_loadable"] == 10
    # The BAM: its header without samtools' own @PG line.
    bam = rec["products"]["bam"]
    header = sh(f"samtools view -H --no-PG {_capture_file(w, 'bam')}").stdout
    assert bam["header_sha256"] == _sha(header) and bam["n_contigs"] == 2, bam
    assert bam["contig_list_sha256"] == _sha("chr1\nchr2\n")
    assert bam["vcf_header_contig_order_matches_bam"] is True
    assert bam["n_vcf_header_contigs_in_bam"] == 2
    assert bam["record_contig_order_matches_bam"] is True and bam["record_contigs_not_in_bam"] == []
    assert bam["object_id"] == "not_supplied"
    # Each barcode set: its list, and each engine's files and axes.
    sets = rec["products"]["barcode_sets"]
    assert sorted(sets) == ["cells", "empties"]
    cells = sets["cells"]
    assert cells["barcode_list"]["n_barcodes"] == 4
    assert cells["barcode_list"]["barcode_axis_sha256"] == _sha("".join(b + "\n" for b in FAKE_CELLS))
    assert cells["barcode_list"]["barcode_members_sha256"] == _sha(
        "".join(b + "\n" for b in sorted(FAKE_CELLS)))
    assert sorted(cells["engines"]) == ["cellsnp", "popscle", "souporcell"]
    want = {"cellsnp": (dirs["cellsnp"], len(FAKE_CELLSNP_RECORDS), "sorted"),
            "souporcell": (dirs["souporcell"], len(FAKE_SCAN_RECORDS), "same"),
            "popscle": (dirs["popscle"], len(FAKE_POPSCLE_RECORDS), "sorted")}
    for engine, (d, n_rows, order) in want.items():
        e = cells["engines"][engine]
        on_disk = sorted(p.name for p in d.iterdir() if p.is_file())
        assert sorted(e["files"]) == on_disk, (engine, sorted(e["files"]), on_disk)
        for name, f in e["files"].items():
            assert f["sha256"] == _file_sha(d / name), (engine, name)
        assert e["row_axis"]["n_rows"] == n_rows, (engine, e["row_axis"])
        ax = e["barcode_axis"]
        assert (ax["order_against_list"], ax["members_equal_list"], ax["n_barcodes"]) == (
            order, True, 4), (engine, ax)
        for m in e["matrices"].values():
            assert m["rows_equal_row_axis"] and m["cols_equal_barcode_axis"], (engine, m)
            assert m["entries_equal_lines"], (engine, m)
    assert sorted(cells["engines"]["cellsnp"]["matrices"]) == [
        "cellSNP.tag.AD.mtx", "cellSNP.tag.DP.mtx", "cellSNP.tag.OTH.mtx"]
    assert sorted(cells["engines"]["souporcell"]["matrices"]) == ["alt.mtx", "ref.mtx"]
    emp = sets["empties"]
    assert emp["barcode_list"]["source"] == "select_empty_barcodes"
    assert sorted(emp["engines"]) == ["cellsnp"]
    assert emp["engines"]["cellsnp"]["row_axis"]["n_rows"] == len(FAKE_EMPTY_RECORDS)
    assert emp["engines"]["cellsnp"]["barcode_axis"]["members_equal_list"] is True
    # The tree's logs are placeholders, not the engines' own: each is read and
    # digested under its file name, and no producer fact comes from it.
    for s in sets.values():
        for engine, e in s["engines"].items():
            p = e["producer"]
            assert p["n_logs_read"] == p["n_logs_expected"] == len(p["log_sha256"]), (engine, p)
            assert (p["version"], p["options"], p["bam"]) == (UNAVAILABLE,) * 3, (engine, p)
            assert set(p["from_logs"].values()) == {UNAVAILABLE}, (engine, p)
    assert cells["engines"]["popscle"]["producer"]["n_logs_expected"] == 22
    assert sorted(cells["engines"]["souporcell"]["producer"]["log_sha256"]) == [
        "covered_variants.log", "vartrix.log"]
    assert sorted(emp["engines"]["cellsnp"]["producer"]["log_sha256"]) == ["cap1.log"]
    # The tables, with their rows, digests and domains; no other QC file is
    # declared without qc_scan_depth.
    qc = _panel_paths(w)[0].parent
    domains = {"panel_records.pileup.tsv.gz": "panel_records",
               "panel_samples.pileup.tsv": "panel_samples",
               "matrices.pileup.tsv": "engine_matrices",
               "cells.pileup.tsv.gz": "predemux_cells",
               "empties/matrices.pileup.tsv": "engine_matrices",
               "empties/cells.pileup.tsv.gz": "empties",
               "rows.pileup.tsv.gz": "engine_rows",
               "empties/rows.pileup.tsv.gz": "engine_rows",
               "empties/droplets.pileup.empties.tsv.gz": "raw_matrix_from_lower_bound",
               "empties/umi_bins.pileup.empties.tsv": "raw_matrix_umi_bins"}
    assert rec["tables"] == {
        rel: {"n_rows": _file_bytes(qc / rel).count(b"\n") - 1, "domain": domain,
              "sha256": _file_sha(qc / rel)} for rel, domain in domains.items()}, rec["tables"]
    assert rec["tables"]["panel_records.pileup.tsv.gz"]["n_rows"] == 12
    n_rows = len(FAKE_CELLSNP_RECORDS) + len(FAKE_SCAN_RECORDS) + len(FAKE_POPSCLE_RECORDS)
    assert rec["tables"]["rows.pileup.tsv.gz"]["n_rows"] == n_rows
    assert rec["tables"]["empties/rows.pileup.tsv.gz"]["n_rows"] == len(FAKE_EMPTY_RECORDS)
    assert rec["qc_files"] == {}
    # Written with qc_io.write_json; the BAM header is temporary and gone.
    assert _run_json(w).read_text() == json.dumps(rec, sort_keys=True, indent=2) + "\n"
    assert not (qc / "bam_header.sam").exists()
    # Two runs on one tree write the same bytes.
    first = _run_json(w).read_bytes()
    time.sleep(1.1)
    _, ran = _record(w, ["--forcerun=qc_run_record"])
    assert ran == ["qc_bam_header", "qc_run_record"] and _run_json(w).read_bytes() == first, ran
    assert assert_qc_tables_pass(*(qc / rel for rel in domains)) == 10


def test_run_record_reads_kept_logs(w):
    # With the engines' logs on the tree, the record states what each log gives.
    fake_pileup(w)
    fake_logs(w)
    rec, _ = _record(w)
    cells = rec["products"]["barcode_sets"]["cells"]["engines"]
    cs = cells["cellsnp"]["producer"]
    assert (cs["n_logs_expected"], cs["n_logs_read"], sorted(cs["log_sha256"])) == (
        1, 1, ["cap1.log"]), cs
    assert cs["from_logs"] == {"n_candidate_variants": 10, "n_barcodes": 4,
                               "max_depth_unlimited": True, "finished": True,
                               "n_candidate_variants_equal_panel_loadable": True}, cs
    assert (cs["version"], cs["options"], cs["bam"]) == (UNAVAILABLE,) * 3   # 1.2.2 logs none
    so = cells["souporcell"]["producer"]
    assert so["n_logs_read"] == 2 and so["from_logs"] == {"scan_samtools_version": "1.22"}, so
    assert so["version"] == UNAVAILABLE
    ps = cells["popscle"]["producer"]
    assert (ps["n_logs_expected"], ps["n_logs_read"]) == (22, 22), ps
    assert ps["options"] == FAKE_POPSCLE_OPTIONS, ps["options"]
    assert ps["from_logs"] == {"n_markers_read": len(FAKE_POPSCLE_RECORDS),
                               "options_agree_across_logs": True}, ps
    assert ps["bam"] == UNAVAILABLE
    emp = rec["products"]["barcode_sets"]["empties"]["engines"]["cellsnp"]["producer"]
    assert emp["from_logs"]["n_barcodes"] == len(FAKE_EMPTY_UMIS), emp
    # A log is not an input: removing one plans nothing, and a forced run says so.
    logs = fake_logs(w)
    logs["cellsnp"].unlink()
    plan, out = planned_rules(w)
    assert "qc_run_record" not in plan and "qc_bam_header" not in plan, out
    rec, _ = _record(w, ["--forcerun=qc_run_record"])
    cs = rec["products"]["barcode_sets"]["cells"]["engines"]["cellsnp"]["producer"]
    assert cs["n_logs_read"] == 0 and cs["from_logs"]["n_candidate_variants"] == UNAVAILABLE
    assert cs["from_logs"]["n_candidate_variants_equal_panel_loadable"] == UNAVAILABLE
    # A tree with no log at all, as a copy tracked by DVC often is.
    shutil.rmtree(_config_path(w, "outs", "logs"))
    rec, _ = _record(w, ["--forcerun=qc_run_record"])
    for s in rec["products"]["barcode_sets"].values():
        for engine, e in s["engines"].items():
            p = e["producer"]
            assert p["n_logs_read"] == 0 and p["log_sha256"] == {}, (engine, p)
            assert set(p["from_logs"].values()) == {UNAVAILABLE}, (engine, p)
    # The real cellsnp-lite of the unit environment writes a log the record reads.
    target = _config_path(w, "outs", "root") / "cellsnp/short/cap1/cellSNP.tag.AD.mtx"
    w.snakemake([target], extra=["--forcerun=cellsnp_pileup"])
    rec, _ = _record(w)
    cs = rec["products"]["barcode_sets"]["cells"]["engines"]["cellsnp"]["producer"]
    assert cs["from_logs"]["n_candidate_variants"] == 10, cs
    assert cs["from_logs"]["n_candidate_variants_equal_panel_loadable"] is True, cs


def test_run_record_digest_controls(w):
    # Each control changes the digest that names it, and run_id.
    fake_pileup(w)
    base, _ = _record(w)

    def again(vcf_lines=None, samples=FAKE_SAMPLES, barcodes=None, contigs=FAKE_CONTIGS):
        """The record after new inputs at the configured paths: the site VCF
        (and its index) with its header's ##contig lines in the order of
        `contigs`, the barcode list."""
        time.sleep(1.1)
        if vcf_lines is not None:
            src = w.path("control.vcf")
            header = _vcf_header().replace("\t".join(FAKE_SAMPLES), "\t".join(samples))
            header = header.replace("".join(f"##contig=<ID={c},length={n}>\n"
                                            for c, n in FAKE_CONTIGS.items()),
                                    "".join(f"##contig=<ID={c},length={n}>\n"
                                            for c, n in contigs.items()))
            src.write_text(header + "".join(ln + "\n" for ln in vcf_lines))
            _rewrite_input(_config_path(w, "deps", "sites_vcf"), lambda p: sh(
                f"bcftools view --no-version -Oz -o {p} {src} && bcftools index -f {p}"))
        if barcodes is not None:
            _rewrite_input(_capture_file(w, "barcodes"),
                     lambda p: _gz(p, "".join(b + "\n" for b in barcodes)))
        rec, _ = _record(w)
        return rec

    lines = [_vcf_line(i) for i in range(1, len(FAKE_PANEL) + 1)]
    bp = base["products"]["panel"]
    # One sample's genotypes replaced.
    rec = again([ln.rsplit("\t", 1)[0] + "\t0/0" for ln in lines])
    p = rec["products"]["panel"]
    assert p["panel_records_sha256"] != bp["panel_records_sha256"]
    assert (p["site_axis_sha256"], p["panel_samples_sha256"]) == (
        bp["site_axis_sha256"], bp["panel_samples_sha256"])
    assert rec["run_id"] != base["run_id"]
    # Two sample columns swapped, with their genotypes.
    swapped = ["\t".join(f[:9] + [f[10], f[9], f[11]]) for f in (ln.split("\t") for ln in lines)]
    rec = again(swapped, samples=[FAKE_SAMPLES[1], FAKE_SAMPLES[0], FAKE_SAMPLES[2]])
    p = rec["products"]["panel"]
    assert p["panel_samples_sha256"] != bp["panel_samples_sha256"]
    assert p["panel_records_sha256"] != bp["panel_records_sha256"]
    assert p["site_axis_sha256"] == bp["site_axis_sha256"] and rec["run_id"] != base["run_id"]
    # The barcodes reordered, with the same members: the ordered digest moves,
    # the member digest does not, and souporcell's axis (in the old order) is
    # now in neither the list's order nor byte order.
    rec = again(lines, barcodes=FAKE_CELLS[::-1])
    bl, bbl = rec["products"]["barcode_sets"]["cells"]["barcode_list"], \
        base["products"]["barcode_sets"]["cells"]["barcode_list"]
    assert bl["barcode_axis_sha256"] != bbl["barcode_axis_sha256"]
    assert bl["barcode_members_sha256"] == bbl["barcode_members_sha256"]
    ax = rec["products"]["barcode_sets"]["cells"]["engines"]["souporcell"]["barcode_axis"]
    assert (ax["order_against_list"], ax["members_equal_list"]) == ("other", True), ax
    assert rec["run_id"] != base["run_id"]
    # The two contig orders, each against the BAM's chr1, chr2. The header
    # lists chr2 first, as popscle refuses, over records in the BAM's order;
    # then the header in the BAM's order over chr2's records first.
    bb = base["products"]["bam"]
    assert (bb["vcf_header_contig_order_matches_bam"], bb["record_contig_order_matches_bam"]) \
        == (True, True), bb
    rec = again(lines, barcodes=FAKE_CELLS, contigs={"chr2": 1000, "chr1": 1000})
    b, p = rec["products"]["bam"], rec["products"]["panel"]
    assert (b["vcf_header_contig_order_matches_bam"], b["record_contig_order_matches_bam"]) \
        == (False, True), b
    assert p["vcf_header_contig_list_sha256"] == _sha("chr2\nchr1\n") and p["n_vcf_header_contigs"] == 2
    assert p["panel_records_sha256"] == bp["panel_records_sha256"] and rec["run_id"] != base["run_id"]
    chr2_first = [ln for ln in lines if ln.startswith("chr2\t")] + \
        [ln for ln in lines if ln.startswith("chr1\t")]
    rec = again(chr2_first, barcodes=FAKE_CELLS)
    b, p = rec["products"]["bam"], rec["products"]["panel"]
    assert (b["vcf_header_contig_order_matches_bam"], b["record_contig_order_matches_bam"]) \
        == (True, False), b
    assert p["record_contig_order"] == ["chr2", "chr1"] and p["contigs_in_one_block_each"], p
    # Back to the base inputs: the base record again, byte for byte.
    rec = again(lines, barcodes=FAKE_CELLS)
    assert rec == base
    # A configured path is kept in the record and left out of run_id, since
    # each file it names is named by its digest; a parameter is not.
    sys.path.insert(0, str(SCRIPTS))
    import qc_run_record
    moved = copy.deepcopy(base)
    cfg = moved["collector"]["config"]
    cfg["inputs"] = {k: "/elsewhere/" + k for k in cfg["inputs"]}
    cfg["panel"]["common_sites"] = "/elsewhere/common_sites.vcf.gz"
    assert moved != base and qc_run_record.run_id(moved) == base["run_id"]
    cfg["parameters"]["souporcell"]["min_cov"] += 1
    assert qc_run_record.run_id(moved) != base["run_id"]


def test_run_record_golden_skips_commit_keys_and_log_digests(w):
    # The golden comparison leaves out git_commit, git_dirty, consumer_commit
    # and the log digests, and sees a change to any other value of the record.
    fake_pileup(w)
    rec, _ = _record(w)
    cg = _compare_golden()
    path = w.path("run.json")

    def key(obj):
        path.write_text(json.dumps(obj))
        return cg.content_key(path)

    base = key(rec)
    other = copy.deepcopy(rec)
    other["collector"].update(git_commit="0" * 40, git_dirty=True, consumer_commit="abc")
    producer = other["products"]["barcode_sets"]["cells"]["engines"]["cellsnp"]["producer"]
    producer["log_sha256"] = {"cap1.log": "0" * 64}
    assert key(other) == base

    def leaves(obj, at=()):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield from leaves(v, at + (k,))
        elif isinstance(obj, list) and obj:
            for i, v in enumerate(obj):
                yield from leaves(v, at + (i,))
        else:
            yield at

    n = 0
    for at in leaves(rec):
        changed = copy.deepcopy(rec)
        parent = changed
        for k in at[:-1]:
            parent = parent[k]
        parent[at[-1]] = "changed" if parent[at[-1]] != "changed" else "other"
        skipped = at[-1] in ("git_commit", "git_dirty", "consumer_commit") or "log_sha256" in at
        assert (key(changed) == base) == skipped, at
        n += 1
    assert n > 100, n


def test_run_record_one_engine_and_supplied_ids(w):
    # One engine, cells only, a consumer commit from the config and a BAM object
    # id from the captures sheet, each written as given.
    fake_pileup(w, {"engines": ["cellsnp"], "barcode_sets": ["cells"],
                    "consumer_commit": "0123abc"})
    caps = pd.read_csv(w.path("captures.csv"), dtype=str)
    rows = [dict(caps.iloc[0], bam_object_id="md5:00ff")]
    w.write_captures(rows, list(caps.columns) + ["bam_object_id"])
    rec, ran = _record(w)
    assert ran == [r for r in RUN_RECORD_RULES
                   if r not in ("qc_row_map_empties", "qc_empties_selection")], ran
    assert rec["collector"]["config"]["engines"] == ["cellsnp"]
    assert rec["collector"]["consumer_commit"] == "0123abc"
    assert rec["products"]["bam"]["object_id"] == "md5:00ff"
    sets = rec["products"]["barcode_sets"]
    assert sorted(sets) == ["cells"] and sorted(sets["cells"]["engines"]) == ["cellsnp"]
    assert "souporcell" not in rec["collector"]["config"]["parameters"]
    # The consumer commit is read at run time: a new value plans nothing.
    write_fake_config(w, {"engines": ["cellsnp"], "barcode_sets": ["cells"],
                          "consumer_commit": "4567def"})
    plan, out = planned_rules(w)
    assert "qc_run_record" not in plan and "qc_bam_header" not in plan, out


def test_run_record_lists_scan_depth_files(w):
    # Under qc_scan_depth the scan-depth table is a declared table and its JSON
    # a declared QC file, listed with their digests; for a capture the souporcell
    # engine does not run on, neither is declared.
    fake_pileup(w, {"qc_scan_depth": True})
    w.snakemake(extra=[str(_run_json(w)), "--allowed-rules", *RUN_RECORD_RULES,
                       *SCAN_DEPTH_RULES])
    rec = json.loads(_run_json(w).read_text())
    _, table, check = _scan_paths(w)
    assert rec["tables"]["panel_records.pileup.scan.tsv.gz"] == {
        "n_rows": 0, "domain": "panel_records_with_depth", "sha256": _file_sha(table)}, rec["tables"]
    assert rec["qc_files"] == {"panel_records.pileup.scan.json": {"sha256": _file_sha(check)}}
    write_fake_config(w, {"qc_scan_depth": True, "engines": ["cellsnp", "popscle"]})
    plan, out = planned_rules(w)
    assert not set(plan) & set(SCAN_DEPTH_RULES), out
    rec, _ = _record(w)
    assert "panel_records.pileup.scan.tsv.gz" not in rec["tables"] and rec["qc_files"] == {}


def test_run_record_module_commit(w):
    # git_commit and git_dirty from the module's own checkout, and "unavailable"
    # for a folder that is not the top of one, with the reason in git_dirty.
    sys.path.insert(0, str(SCRIPTS))
    import qc_run_record
    repo = w.path("repo")
    repo.mkdir()
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t", GIT_COMMITTER_NAME="t",
               GIT_COMMITTER_EMAIL="t@t", GIT_CONFIG_GLOBAL="/dev/null")
    for cmd in ["git init -q .", "git config core.hooksPath /dev/null",
                "touch a.txt", "git add a.txt", "git commit -q -m one"]:
        subprocess.run(cmd, shell=True, cwd=repo, check=True, env=env)
    head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True,
                          capture_output=True, check=True).stdout.strip()
    assert qc_run_record.module_commit(str(repo)) == (head, False)
    (repo / "untracked.txt").write_text("x\n")
    assert qc_run_record.module_commit(str(repo)) == (head, False)   # untracked: not dirty
    (repo / "a.txt").write_text("edited\n")
    assert qc_run_record.module_commit(str(repo)) == (head, True)
    (repo / "sub").mkdir()
    assert qc_run_record.module_commit(str(repo / "sub")) == (
        "unavailable", "unavailable: not the top of a git checkout")
    assert qc_run_record.module_commit(str(w.path("not_a_repo"))) == (
        "unavailable", "unavailable: git could not read the checkout")


# --------------------------------------------------------------------------- #
# The row map (rules qc_row_map and qc_row_map_empties)
# --------------------------------------------------------------------------- #
ROWS_HEADER = ["capture_id", "pileup_engine", "cellsnp_row", "vartrix_row", "popscle_snp_id",
               "chrom", "pos", "ref", "alt", "panel_record_idx", "n_candidate_parents",
               "mapping_status", "panel_records_sha256"]
U, R, I, N, O = ("unique", "repeated_emission", "one_of_identical_alleles", "not_in_panel",
                 "out_of_order")


def _row_map_module():
    sys.path.insert(0, str(SCRIPTS))
    import qc_row_map
    return qc_row_map


def _sites(rows):
    """A frame of (chrom, pos, ref, alt) rows, as the row map reads a file."""
    return pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt"]).astype(
        {"chrom": "category", "pos": "int64", "ref": "category", "alt": "category"})


def _walk(panel, rows, **kw):
    """(statuses, panel_record_idx with "" for empty, n_candidate_parents) of
    a sites-only walk."""
    m = _row_map_module()
    pk, rk = m.key_codes(_sites(panel), _sites(rows))
    status, idx, n = m.walk(pk, rk, row_groups=m.contig_codes(_sites(panel), _sites(rows)), **kw)
    return [m.STATUSES[s] for s in status], [int(i) or "" for i in idx], n.tolist()


# The worked example of docs/qc_tables.md ("The row map").
EXAMPLE_PANEL = [("chr1", 100, "A", "G"), ("chr1", 200, "C", "T"), ("chr1", 200, "C", "T"),
                 ("chr1", 300, "G", "A"), ("chr1", 400, "T", "C")]
EXAMPLE_ROWS = [("chr1", 200, "C", "T"), ("chr1", 400, "T", "C"), ("chr1", 400, "T", "C"),
                ("chr1", 300, "G", "A"), ("chr1", 500, "A", "C")]


def test_row_map_walk_rules(w):
    # The worked example: one row of each status.
    assert _walk(EXAMPLE_PANEL, EXAMPLE_ROWS) == (
        [I, U, R, O, N], ["", 5, 5, "", ""], [2, 1, 1, 1, 0])
    # Cases by hand, each against the same panel.
    cases = [
        # an ordinary match, skipping records the file left out
        ([0, 3, 4], [U, U, U], [1, 4, 5]),
        # both copies of an allele kept: neither can be named, the walk moves on
        ([1, 2, 3], [I, I, U], ["", "", 4]),
        # one surviving copy of the twins
        ([0, 1, 4], [U, I, U], [1, "", 5]),
        # a row that goes backwards, then a repeat of it: both out of order
        ([3, 0, 0, 4], [U, O, O, U], [4, "", "", 5]),
        # a twin after the walk passed both copies: out of order
        ([3, 1], [U, O], [4, ""]),
        # a twin repeated after the walk took the last copy: one of the twins
        ([2, 2, 2], [I, I, I], ["", "", ""]),
        # a record written three times in a row
        ([0, 0, 0, 3], [U, R, R, U], [1, 1, 1, 4]),
        # no row at all
        ([], [], []),
    ]
    for rows, statuses, idx in cases:
        got = _walk(EXAMPLE_PANEL, [EXAMPLE_PANEL[i] for i in rows])
        assert got[:2] == (statuses, idx), (rows, got)
        # the exact loop over rows with several candidates gives the same
        assert _walk(EXAMPLE_PANEL, [EXAMPLE_PANEL[i] for i in rows], max_rounds=0) == got, rows
    # Each contig is walked on its own: contigs may come in another order than
    # the panel's (popscle's merged file lists chr1 to chr22 in number order),
    # and a row going backwards within its contig is still out of order.
    two = [("chr1", 100, "A", "G"), ("chr1", 200, "C", "T"), ("chr2", 100, "G", "A"),
           ("chr2", 200, "T", "C"), ("chr2", 200, "T", "C")]
    for rows, want in [([2, 3, 0, 1], [U, I, U, U]), ([3, 2], [I, O]), ([2, 0, 1, 2], [U, U, U, O])]:
        got = _walk(two, [two[i] for i in rows])
        assert got[0] == want and got == _walk(two, [two[i] for i in rows], max_rounds=0), (rows, got)
    assert _walk(two, [two[1], two[2], two[0]])[0] == [U, U, O]
    # A chain of twins: each row's pick depends on the one before it.
    panel = [("chr1", 100 + k // 2, "A", "G") for k in range(12)]
    rows = [panel[k] for k in range(0, 12, 2)] + [panel[0]]
    fast, exact = _walk(panel, rows), _walk(panel, rows, max_rounds=0)
    assert fast == exact and fast[0] == [I] * 6 + [O], fast


def _rows_table(path):
    with gzip.open(path, "rt", newline="") as fh:
        lines = fh.read().splitlines()
    assert lines[0].split("\t") == ROWS_HEADER, lines[0]
    return [dict(zip(ROWS_HEADER, ln.split("\t"))) for ln in lines[1:]]


def test_row_map_fake_tree(w):
    fake_pileup(w)
    rec, ran = _record(w)
    qc = _panel_paths(w)[0].parent
    sha = json.loads(_panel_paths(w)[2].read_text())["panel_records_sha256"]
    rows = _rows_table(qc / "rows.pileup.tsv.gz")
    assert {r["panel_records_sha256"] for r in rows} == {sha} and {r["capture_id"] for r in rows} == {"cap1"}

    def engine(name, col):
        return [(int(r[col]), r["chrom"] + ":" + r["pos"], r["panel_record_idx"],
                 int(r["n_candidate_parents"]), r["mapping_status"])
                for r in rows if r["pileup_engine"] == name]

    def want(records, file_rows, statuses):
        return [(f, FAKE_PANEL[rec - 1][1] + ":" + str(FAKE_PANEL[rec - 1][2]),
                 str(rec) if s in (U, R) else "", 2 if s == I else 1, s)
                for f, rec, s in zip(file_rows, records, statuses)]

    # cellsnp-lite: sites only, so the twins (records 5 and 6) cannot be named;
    # it could not load records 4 (two ALT) and 12 (a deletion), and the walk
    # passes over them.
    sites_only = [U, U, U, I, I, U, U, U, U, U]
    assert engine("cellsnp", "cellsnp_row") == want(
        FAKE_CELLSNP_RECORDS, range(1, 11), sites_only)
    # popscle: the same records, its own SNP ids from 0.
    assert engine("popscle", "popscle_snp_id") == want(
        FAKE_POPSCLE_RECORDS, range(0, 10), sites_only)
    # variants.vcf: whole records, so each twin is resolved by its genotypes;
    # the deletion's second row is a repeated emission of the scan.
    assert engine("souporcell", "vartrix_row") == want(
        FAKE_SCAN_RECORDS, range(1, 12), [U] * 10 + [R])
    # The other two file-row columns are empty on every row.
    for r in rows:
        assert sum(r[c] != "" for c in ["cellsnp_row", "vartrix_row", "popscle_snp_id"]) == 1, r
    emp = _rows_table(qc / "empties/rows.pileup.tsv.gz")
    assert [(r["pileup_engine"], r["cellsnp_row"], r["panel_record_idx"], r["mapping_status"])
            for r in emp] == [("cellsnp", str(i), str(rec), U)
                              for i, rec in enumerate(FAKE_EMPTY_RECORDS, 1)], emp
    assert assert_qc_tables_pass(qc / "rows.pileup.tsv.gz", qc / "empties/rows.pileup.tsv.gz") == 2
    # The run record counts each engine's rows by status.
    sets = rec["products"]["barcode_sets"]
    zero = {s: 0 for s in [U, R, I, N, O]}
    for s, e, by in [("cells", "cellsnp", {U: 8, I: 2}), ("cells", "popscle", {U: 8, I: 2}),
                     ("cells", "souporcell", {U: 10, R: 1}), ("empties", "cellsnp", {U: 3})]:
        rm = sets[s]["engines"][e]["row_map"]
        assert rm == {"n_rows": sum(by.values()), "n_rows_by_status": dict(zero, **by),
                      "n_rows_resolved_unique": by[U], "n_rows_equal_row_axis": True,
                      "contig_order_matches_panel": True}, (s, e, rm)


def test_row_map_hand_written_files(w):
    # Engine files written by hand beside fake_pileup's tree, mapped by the
    # row map's script against the tree's panel table.
    fake_pileup(w)
    w.snakemake(_panel_paths(w))
    m = _row_map_module()
    qc = _panel_paths(w)[0].parent
    base = {"panel": str(qc / "panel.pileup.json"), "panel_records": str(qc / "panel_records.pileup.tsv.gz"),
            "vcf": str(_config_path(w, "deps", "sites_vcf"))}

    def run(cellsnp=None, variants=None, popscle=None):
        inputs = dict(base)
        if cellsnp is not None:
            body = "".join(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\tAD=0;DP=1;OTH=0\n" for c, p, r, a in cellsnp)
            _bgzip(w.path("hand_base.vcf.gz"), "##fileformat=VCFv4.2\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + body)
            inputs["cellsnp"] = str(w.path("hand_base.vcf.gz"))
        if variants is not None:
            w.path("hand_variants.vcf").write_text(_vcf_header() + "".join(ln + "\n" for ln in variants))
            inputs["souporcell"] = str(w.path("hand_variants.vcf"))
        if popscle is not None:
            _gz(w.path("hand_var.gz"), "#SNP_ID\tCHROM\tPOS\tREF\tALT\tAF\n" + "".join(
                f"{i}\t{c}\t{p}\t{r}\t{a}\t0.5\n" for i, (c, p, r, a) in enumerate(popscle)))
            inputs["popscle"] = str(w.path("hand_var.gz"))
        out = w.path("hand") / "rows.pileup.tsv.gz"
        out.parent.mkdir(exist_ok=True)
        with open(w.path("hand.log"), "w") as log:
            m.main("cap1", inputs, str(out), log)
        assert_qc_tables_pass(out)
        return [(r["pileup_engine"], r["panel_record_idx"], r["n_candidate_parents"],
                 r["mapping_status"]) for r in _rows_table(out)]

    site = [rec[1:5] for rec in FAKE_PANEL]   # (chrom, pos, ref, alt) of each record
    line = [_vcf_line(i) for i in range(1, len(FAKE_PANEL) + 1)]
    # One surviving twin (record 6 of 5 and 6): a sites-only file cannot name
    # it; variants.vcf, which carries its genotypes, can.
    assert run(cellsnp=[site[0], site[5], site[6]]) == [
        ("cellsnp", "1", "1", U), ("cellsnp", "", "2", I), ("cellsnp", "7", "1", U)]
    assert run(variants=[line[0], line[5], line[6]]) == [
        ("souporcell", "1", "1", U), ("souporcell", "6", "1", U), ("souporcell", "7", "1", U)]
    # A substituted row: a site the panel does not hold, and record 1's alleles
    # with other genotypes in variants.vcf.
    assert run(cellsnp=[site[0], ("chr1", 150, "A", "T"), site[6]])[1] == ("cellsnp", "", "0", N)
    other = line[0].rsplit("\t", 3)[0] + "\t1/1\t1/1\t1/1"
    assert run(variants=[other, line[1]]) == [
        ("souporcell", "", "0", N), ("souporcell", "2", "1", U)]
    # An unsorted row: record 2 after record 3.
    assert run(popscle=[site[0], site[2], site[1], site[6]]) == [
        ("popscle", "1", "1", U), ("popscle", "3", "1", U), ("popscle", "", "1", O),
        ("popscle", "7", "1", U)]
    # Records 3, 5 and 7: the two-ALT record 4 between them, which cellsnp-lite
    # cannot load, is passed over (record 5 is one of the twins).
    assert [r[3] for r in run(cellsnp=[site[2], site[4], site[6]])] == [U, I, U]
    # Lower case in the engine's file matches the panel's upper case.
    assert run(cellsnp=[("chr1", 100, "a", "g")]) == [("cellsnp", "1", "1", U)]
    # popscle's contigs in another order than the panel's (chr2 before chr1),
    # each in the panel's order: every row is resolved.
    assert [r[3] for r in run(popscle=[site[7], site[8], site[0], site[1]])] == [U] * 4
    # Empty engine files: a header and no row.
    assert run(cellsnp=[], popscle=[]) == []
    # All three engines in one table, ordered by engine then file row.
    got = run(cellsnp=[site[0]], variants=[line[1]], popscle=[site[2]])
    assert [r[0] for r in got] == ["cellsnp", "popscle", "souporcell"], got
# The empties set's selection (rule qc_empties_selection, and the empties set's
# selection block of run.json)
# --------------------------------------------------------------------------- #
EMPTIES_TABLES = ["droplets.pileup.empties.tsv.gz", "umi_bins.pileup.empties.tsv"]
DROPLETS_HEADER = ["capture_id", "barcode", "n_umi_gex", "in_barcode_list", "in_window",
                   "is_selected"]
UMI_BINS_HEADER = ["capture_id", "umi_bin_lo", "umi_bin_hi", "bin_in_window",
                   "n_barcodes_outside_list", "n_umi_outside_list", "n_barcodes_in_list",
                   "n_umi_in_list"]
# The finished tree of fake_pileup: the unit raw matrix (RAW_GEX_TOTALS), the
# list FAKE_CELLS and the selector's window [10, 100]. Written by hand from the
# matrix. CGCG-1 (no gene-expression UMI, 20 antibody UMIs) and CTCT-1 (1 UMI)
# are below the lower bound and outside the list, so they have no row.
FAKE_DROPLETS_TABLE = [
    ["AAAA-1", 500, "true", "false", "false"],   # in the list, above the window
    ["ACAC-1", 100, "false", "true", "true"],    # the window's upper edge
    ["AGAG-1", 101, "false", "false", "false"],  # one above the upper edge
    ["ATAT-1", 40, "false", "true", "true"],     # its 300 antibody UMIs are not counted
    ["CACA-1", 55, "false", "true", "true"],
    ["CCCC-1", 50, "true", "true", "false"],     # in the window, but in the list
    ["GGGG-1", 9, "true", "false", "false"],     # in the list, below the lower bound
    ["TTTT-1", 10, "true", "true", "false"],     # the window's lower edge, in the list
]
FAKE_UMI_BINS_TABLE = [  # lo, hi, in window, outside the list (barcodes, UMIs), in it
    [0, 0, "false", 1, 0, 0, 0],
    [1, 1, "false", 1, 1, 0, 0],
    [2, 4, "false", 0, 0, 0, 0],
    [5, 9, "false", 0, 0, 1, 9],
    [10, 19, "true", 0, 0, 1, 10],
    [20, 49, "true", 1, 40, 0, 0],
    [50, 99, "true", 1, 55, 1, 50],
    [100, 100, "true", 1, 100, 0, 0],               # the window ends at 100
    [101, 199, "false", 1, 101, 0, 0],
    [200, 499, "false", 0, 0, 0, 0],
    [500, 999, "false", 0, 0, 1, 500],
]
EMPTIES_SELECTED = "ACAC-1\nATAT-1\nCACA-1\n"
EMPTIES_SUMMARY_FIELDS = ["n_raw_barcodes", "n_cell_barcodes", "n_cell_barcodes_in_window",
                          "n_selected", "total_umis_selected"]


def _empties_paths(w, capture="cap1", platform="short"):
    """The two tables of a capture's empties/ QC folder, under outs.qc (default
    <outs.root>/qc) of w's written config."""
    outs = yaml.safe_load(w.path("config.yaml").read_text())["outs"]
    d = w.root / (outs.get("qc") or Path(outs["root"]) / "qc") / platform / capture / "empties"
    return [d / name for name in EMPTIES_TABLES]


def _empties_tables_text(paths):
    with gzip.open(paths[0], "rt", newline="") as fh:
        return fh.read(), paths[1].read_text()


def _window_counts(below, inside, above):
    return {name: {"n_barcodes": n, "n_umi": u}
            for name, (n, u) in [("below_window", below), ("in_window", inside),
                                 ("above_window", above)]}


def _selector_list_check(n_selector=3, n_recomputed=3, only_selector=0, only_recomputed=0,
                         same=True):
    return {"status": "equal" if not only_selector and not only_recomputed else "differ",
            "n_barcodes_selector": n_selector, "n_barcodes_recomputed": n_recomputed,
            "n_only_selector": only_selector, "n_only_recomputed": only_recomputed,
            "is_sorted_selector": True, "same_order": same}


def _fake_selection_block():
    """run.json's empties selection on the finished tree of fake_pileup, by hand."""
    raw = DATA / "raw_matrix"
    return {
        "method": "umi_window", "umi_window": [10, 100],
        "umi_window_source": "select_empty_barcodes summary.csv",
        "umi_window_includes_ends": True, "config_umi_window_status": "same",
        "feature_types_counted": ["Gene Expression"], "leaves_out": "barcode_list",
        "raw_matrix": {
            "n_barcodes": 10, "n_features": 4, "n_features_counted": 3,
            "feature_type_column": True,
            "feature_types": {"Antibody Capture": 1, "Gene Expression": 3},
            "n_entries": 15, "size_line_equals_axes": True,
            "barcodes_sha256": _sha((raw / "barcodes.tsv").read_text()),
            "features_sha256": _sha((raw / "features.tsv").read_text())},
        "barcode_list": {"n_rows": 4, "n_barcodes": 4, "n_in_raw_matrix": 4,
                         "n_not_in_raw_matrix": 0},
        "counts": {"outside_list": _window_counts((2, 1), (3, 195), (1, 101)),
                   "in_list": _window_counts((1, 9), (2, 60), (1, 500))},
        # 195 / (195 + 101), and 195 / (1 + 195 + 101)
        "share_umi_in_window": {"of_outside_list_from_lower_bound": 0.658784,
                                "of_outside_list": 0.656566},
        "checks": {
            "selector_list": _selector_list_check(),
            "selector_summary": {"status": "equal", "fields": EMPTIES_SUMMARY_FIELDS,
                                 "fields_that_differ": []}},
    }


def test_empties_selection_tables_and_record(w):
    dirs = fake_pileup(w)
    paths = _empties_paths(w)
    res = w.snakemake(paths)
    assert _ran(res) == ["qc_empties_selection"], res.stdout + res.stderr
    droplets, bins = _empties_tables_text(paths)
    assert droplets == _tsv(DROPLETS_HEADER, FAKE_DROPLETS_TABLE), droplets
    assert bins == _tsv(UMI_BINS_HEADER, FAKE_UMI_BINS_TABLE), bins
    assert assert_qc_tables_pass(*paths) == 2
    assert sum(r[3] + r[5] for r in FAKE_UMI_BINS_TABLE) == len(RAW_GEX_TOTALS)
    # The run record: the selection's facts and checks under the empties set;
    # the selected list's digest and the pileup's barcode axis are its own.
    rec, _ = _record(w)
    sets = rec["products"]["barcode_sets"]
    assert sets["empties"]["selection"] == _fake_selection_block(), sets["empties"]["selection"]
    assert "selection" not in sets["cells"]
    assert sets["empties"]["barcode_list"]["barcode_axis_sha256"] == _sha(EMPTIES_SELECTED)
    ax = sets["empties"]["engines"]["cellsnp"]["barcode_axis"]
    assert (ax["members_equal_list"], ax["order_against_list"]) == (True, "same"), ax
    assert ax["barcode_axis_sha256"] == _sha(EMPTIES_SELECTED)
    # Byte-identical on a second run, and outside Snakemake on the same inputs.
    first = [p.read_bytes() for p in paths]
    time.sleep(1.1)
    w.snakemake(paths, extra=["--forcerun=qc_empties_selection"])
    assert [p.read_bytes() for p in paths] == first
    cli = w.path("cli")
    cli.mkdir()
    subprocess.run([sys.executable, str(SCRIPTS / "qc_empties_selection.py"), "cap1",
                    str(w.path("raw_feature_bc_matrix")), str(w.path("barcodes.tsv.gz")),
                    str(dirs["empties_selection"] / "summary.csv")]
                   + [str(cli / n) for n in EMPTIES_TABLES],
                   check=True, capture_output=True, text=True)
    assert [(cli / n).read_bytes() for n in EMPTIES_TABLES] == first


def test_empties_selection_checks_are_recorded(w):
    # A selector list or summary that no longer matches its inputs, and a config
    # window that differs from the selector's, are recorded values; the jobs
    # succeed. Only QC rules run (_record), so the edited files are read as they
    # are and nothing is piled again.
    dirs = fake_pileup(w)
    sel = dirs["empties_selection"]
    _record(w)
    _gz(sel / "barcodes.tsv.gz", "ACAC-1\nATAT-1\n")            # CACA-1 removed
    rec, ran = _record(w, ["--forcerun=qc_run_record"])
    emp = rec["products"]["barcode_sets"]["empties"]
    checks = emp["selection"]["checks"]
    assert checks["selector_list"] == _selector_list_check(2, 3, only_recomputed=1,
                                                           same=False), checks
    assert checks["selector_summary"]["status"] == "equal"     # the summary was not edited
    ax = emp["engines"]["cellsnp"]["barcode_axis"]
    assert (ax["members_equal_list"], ax["n_not_in_list"]) == (False, 1), ax   # the pileup's file
    # A summary whose UMI total differs from the raw matrix's.
    _gz(sel / "barcodes.tsv.gz", EMPTIES_SELECTED)
    summary = sel / "summary.csv"
    original = summary.read_text()
    summary.write_text(original.replace(",3,195,", ",3,196,"))
    rec, ran = _record(w, ["--forcerun=qc_run_record"])
    assert "qc_empties_selection" in ran, ran                 # summary.csv is its input
    checks = rec["products"]["barcode_sets"]["empties"]["selection"]["checks"]
    assert checks["selector_list"]["status"] == "equal"
    assert checks["selector_summary"] == {"status": "differ", "fields": EMPTIES_SUMMARY_FIELDS,
                                          "fields_that_differ": ["total_umis_selected"]}, checks
    # The config's window changed after the selector ran: the tables and the
    # selection keep the selector's window, and the record says the two differ.
    summary.write_text(original)
    tables = [p.read_bytes() for p in _empties_paths(w)]
    write_fake_config(w, {"params": {"empties": {"umi_window": [5, 50]}}})
    rec, ran = _record(w, ["--forcerun=qc_empties_selection"])
    selection = rec["products"]["barcode_sets"]["empties"]["selection"]
    assert (selection["umi_window"], selection["config_umi_window_status"]) == (
        [10, 100], "differs"), selection
    assert rec["collector"]["config"]["parameters"]["empties"]["umi_window"] == [5, 50]
    assert [p.read_bytes() for p in _empties_paths(w)] == tables
    assert selection["checks"]["selector_list"]["status"] == "equal"


def test_empties_selection_planned_with_the_empties_set(w):
    fake_pileup(w)
    plan, out = planned_rules(w)                      # FAKE_CONFIG: qc, cells and empties
    assert plan.get("qc_empties_selection") == 1, out
    for overrides in [{"barcode_sets": ["cells"]}, {"qc": False}]:
        write_fake_config(w, overrides)
        plan, out = planned_rules(w)
        assert "qc_empties_selection" not in plan, (overrides, out)


def test_empties_selection_window_edges_and_feature_types(w):
    # The selector and the tables run on the unit raw matrix with a window off
    # the bins' 1, 2, 5 steps, and a list that holds a barcode the raw matrix
    # does not; the selection block is read from them. Then the features file
    # loses its type column, and every feature is counted, the antibody rows
    # included, by both the selector and the tables.
    import qc_empties_selection
    _empties_workdir(w)
    _gz(w.path("barcodes.tsv.gz"), "AAAA-1\nCCCC-1\nZZZZ-1\n")  # ZZZZ-1: not in the raw matrix
    w.write_config({"qc": True, "params": {"empties": {"umi_window": [40, 55]}}})
    paths = _empties_paths(w)
    res = w.snakemake(paths)
    assert _ran(res) == ["qc_empties_selection", "select_empty_barcodes"], res.stdout + res.stderr
    droplets, bins = _empties_tables_text(paths)
    assert droplets == _tsv(DROPLETS_HEADER, [
        ["AAAA-1", 500, "true", "false", "false"],
        ["ACAC-1", 100, "false", "false", "false"],
        ["AGAG-1", 101, "false", "false", "false"],
        ["ATAT-1", 40, "false", "true", "true"],     # the lower edge
        ["CACA-1", 55, "false", "true", "true"],     # the upper edge
        ["CCCC-1", 50, "true", "true", "false"],
    ]), droplets
    assert [ln.split("\t")[1:4] for ln in bins.splitlines()[1:]] == [
        ["0", "0", "false"], ["1", "1", "false"], ["2", "4", "false"], ["5", "9", "false"],
        ["10", "19", "false"], ["20", "39", "false"], ["40", "49", "true"],
        ["50", "55", "true"], ["56", "99", "false"], ["100", "199", "false"],
        ["200", "499", "false"], ["500", "999", "false"]], bins
    assert assert_qc_tables_pass(*paths) == 2
    sel = w.out / "empties/selection/cap1"

    def block(window):
        return qc_empties_selection.selection_block(
            paths[0], paths[1], sel / "summary.csv", w.path("raw_feature_bc_matrix"),
            w.path("barcodes.tsv.gz"), read_barcodes(sel / "barcodes.tsv.gz"), window)

    b = block([40, 55])
    assert b["barcode_list"] == {"n_rows": 3, "n_barcodes": 3, "n_in_raw_matrix": 2,
                                 "n_not_in_raw_matrix": 1}, b["barcode_list"]
    assert b["counts"]["outside_list"]["in_window"] == {"n_barcodes": 2, "n_umi": 95}
    assert {k: c["status"] for k, c in b["checks"].items()} == {
        "selector_list": "equal", "selector_summary": "equal"}, b["checks"]
    assert b["config_umi_window_status"] == "same" and block([10, 100])[
        "config_umi_window_status"] == "differs"
    # No type column: ATAT-1 has 340 UMIs and leaves the window, AAAA-1 has 507.
    raw = w.path("raw_feature_bc_matrix")
    feats = [ln.split("\t")[:2] for ln in (DATA / "raw_matrix/features.tsv").read_text().splitlines()]
    _gz(raw / "features.tsv.gz", "".join("\t".join(f) + "\n" for f in feats))
    shutil.rmtree(w.out / "empties/selection")
    for p in paths:
        p.unlink()
    res = w.snakemake(paths)
    assert _ran(res) == ["qc_empties_selection", "select_empty_barcodes"], res.stdout + res.stderr
    droplets, _ = _empties_tables_text(paths)
    assert "\tATAT-1\t340\tfalse\tfalse\tfalse\n" in droplets
    assert "\tAAAA-1\t507\ttrue\tfalse\tfalse\n" in droplets
    assert read_barcodes(sel / "barcodes.tsv.gz") == ["CACA-1"]
    b = block([40, 55])
    assert (b["feature_types_counted"], b["raw_matrix"]["n_features_counted"]) == ("all", 4)
    assert b["checks"]["selector_list"]["status"] == "equal"


# --------------------------------------------------------------------------- #
def main(argv):
    if argv[1:] == ["--heavy-rules"]:
        print_heavy_rows()
        return 0
    pattern = argv[1] if len(argv) > 1 else ""
    tests = [(n, f) for n, f in sorted(globals().items())
             if n.startswith("test_") and callable(f) and pattern in n]
    failed, skipped = [], []
    for name, fn in tests:
        tmp = Path(tempfile.mkdtemp(prefix="sc_pileup_unit_"))
        try:
            fn(Workdir(tmp))
            print("PASS", name)
            shutil.rmtree(tmp, ignore_errors=True)
        except Skip as why:
            skipped.append(name)
            print("SKIP", name, f"({why})")
            shutil.rmtree(tmp, ignore_errors=True)
        except Exception:
            failed.append(name)
            print("FAIL", name, "(scratch kept at", str(tmp) + ")")
            traceback.print_exc()
    passed = len(tests) - len(failed) - len(skipped)
    print(f"\n{passed}/{len(tests)} passed, {len(skipped)} skipped")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
