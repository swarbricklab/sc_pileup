# qc.smk — additive summary QC metrics for the pileup outputs.
#
# Goal-1 / downstream-neutral: these rules only READ the engines' existing
# outputs and emit CSV summaries; they add nothing to, and change nothing in,
# the pileup data the demux/somatic stages consume. Gated by `qc:` in config
# (default on). Cohort CSV: one row per capture x engine x barcode_set
# (`cells`, plus `empties` -- cellsnp only -- when barcode_sets includes it).
# The per-capture QC tables (docs/qc_tables.md) follow the metrics rules.
# The scan-depth table at the end has its own switch, `qc_scan_depth` (default
# off), because it reads the BAM again.


def _capture_metric_inputs(wildcards):
    """The engine outputs to summarise for this capture (only engines that ran)."""
    cid = wildcards.capture_id
    plat = captures.loc[cid, "platform"]
    files = {}
    if "empties" in barcode_sets:
        base = out_dir / "empties" / "cellsnp" / plat / cid
        files["empties_cellsnp_dp"] = str(base / "cellSNP.tag.DP.mtx")
        files["empties_cellsnp_ad"] = str(base / "cellSNP.tag.AD.mtx")
        files["empties_cellsnp_oth"] = str(base / "cellSNP.tag.OTH.mtx")
        files["empties_summary"] = str(
            out_dir / "empties" / "selection" / cid / "summary.csv"
        )
    if "cells" not in barcode_sets:
        return files
    if "cellsnp" in engines:
        base = out_dir / "cellsnp" / plat / cid
        files["cellsnp_dp"] = str(base / "cellSNP.tag.DP.mtx")
        files["cellsnp_ad"] = str(base / "cellSNP.tag.AD.mtx")
        files["cellsnp_oth"] = str(base / "cellSNP.tag.OTH.mtx")
    if "popscle" in engines and plat in _popscle_platforms:
        base = out_dir / "popscle" / plat / cid
        files["popscle_var"] = str(base / "pileup.var.gz")
        files["popscle_cel"] = str(base / "pileup.cel.gz")
    if "souporcell" in engines and plat in _souporcell_platforms:
        base = out_dir / "souporcell" / plat / cid
        files["souporcell_ref"] = str(base / "ref.mtx")
        files["souporcell_alt"] = str(base / "alt.mtx")
    return files


rule capture_metrics:
    input:
        unpack(_capture_metric_inputs),
    output:
        out_dir / "qc/{platform}/{capture_id}.metrics.csv",
    log:
        logs / "qc/{platform}/{capture_id}.metrics.log",
    params:
        empties="empties" in barcode_sets,
    script:
        "../scripts/capture_metrics.py"


rule cohort_metrics:
    input:
        lambda wc: [
            str(
                out_dir
                / "qc"
                / captures.loc[c, "platform"]
                / (str(c) + ".metrics.csv")
            )
            for c in captures.index
        ],
    output:
        out_dir / "qc/cohort_metrics.csv",
    log:
        logs / "qc/cohort_metrics.log",
    script:
        "../scripts/merge_metrics.py"


# --- The panel: the VCF a capture piles at, read alone ------------------------
# Every per-site QC table joins on panel_record_idx, the 1-based row of the VCF
# the capture's engines pile at (sites_vcf_input: for a somatic capture under
# somatic.non_snv: drop, its biallelic-SNV subset). These two rules read that VCF
# only (no BAM, no matrix) and write the record list with what the VCF says
# about each record, a row per VCF sample column and the panel's digests
# (docs/qc_tables.md). The genotypes are read to class each record: no genotype
# matrix and no per-sample genotype column is written, but a class where every
# sample shares one genotype states that genotype for each of them.
#
# qc_panel_axis runs bcftools in its image and writes three temporary files,
# read only by qc_panel_records. A later rule reads the kept tables and
# panel.pileup.json, never these, so it does not run bcftools again.
rule qc_panel_axis:
    input:
        vcf=sites_vcf_input,
        fasta=qc_ref_fasta,
        fai=qc_ref_fai,
        script=str(Path(workflow.basedir) / "scripts/qc_panel_axis.sh"),
    output:
        records=temp(qc_path("{platform}", "{capture_id}", "panel_axis.records.txt")),
        samples=temp(qc_path("{platform}", "{capture_id}", "panel_axis.samples.txt")),
        summary=temp(qc_path("{platform}", "{capture_id}", "panel_axis.summary.txt")),
    log:
        logs / "qc/{platform}/{capture_id}/panel_axis.log",
    container:
        config["containers"]["bcftools"]
    params:
        fasta=QC_REF_FASTA,
    shell:
        """
        bash {input.script} {input.vcf} {output.records} {output.samples} \
            {output.summary} {params.fasta} >{log} 2>&1
        """


rule qc_panel_records:
    input:
        records=rules.qc_panel_axis.output.records,
        samples=rules.qc_panel_axis.output.samples,
        summary=rules.qc_panel_axis.output.summary,
    output:
        records=qc_path("{platform}", "{capture_id}", "panel_records.pileup.tsv.gz"),
        samples=qc_path("{platform}", "{capture_id}", "panel_samples.pileup.tsv"),
        panel=qc_path("{platform}", "{capture_id}", "panel.pileup.json"),
    log:
        logs / "qc/{platform}/{capture_id}/panel_records.log",
    script:
        "../scripts/qc_panel_records.py"


# --- The depth the covered-variant scan judged (qc_scan_depth: true) ----------
# souporcell_covered_variants reads depth at the positions each record is tested
# at and deletes it. These two rules read the BAM again to keep it: the scan's
# own samtools call, on the BAM and site VCF the scan reads (souporcell_bam,
# sites_vcf_input) with its min_cov and max_cov, over the tested positions and
# the record's own bases (scripts/scan_depth.sh). Then the table
# panel_records.pileup.scan.tsv.gz and its record with a self-check against
# variants.vcf (scripts/scan_depth_table.py). The BAM pass is why this has its
# own switch rather than `qc`. Its per-record output is kept, so that a change
# to the table script runs the script again and not the BAM pass. The unit
# tests' rerun guard digests souporcell_scan_depth and its script, so an edit to
# either shows there. docs/qc_tables.md.
rule souporcell_scan_depth:
    input:
        bam=souporcell_bam,
        bai=souporcell_bai,
        vcf=sites_vcf_input,
        script=str(Path(workflow.basedir) / "scripts/scan_depth.sh"),
    output:
        depth=qc_path(
            "{platform}", "{capture_id}", "panel_records.pileup.scan.depth.txt.gz"
        ),
    log:
        logs / "qc/{platform}/{capture_id}/scan_depth.log",
    container:
        # The scan's image (rules/common.smk), so the depth is samtools' own.
        SAMTOOLS_DEPTH_CONTAINER
    params:
        min_cov=config["params"]["souporcell"]["min_cov"],
        max_cov=config["params"]["souporcell"]["max_cov"],
    shell:
        """
        bash {input.script} {input.bam} {input.vcf} {params.min_cov} \
            {params.max_cov} {output.depth} 2>{log}
        """


rule souporcell_scan_depth_table:
    input:
        depth=rules.souporcell_scan_depth.output.depth,
        vcf=sites_vcf_input,
        variants=out_dir / "souporcell/{platform}/{capture_id}/variants.vcf",
    output:
        table=qc_path("{platform}", "{capture_id}", "panel_records.pileup.scan.tsv.gz"),
        check=qc_path("{platform}", "{capture_id}", "panel_records.pileup.scan.json"),
    log:
        logs / "qc/{platform}/{capture_id}/scan_depth_table.log",
    script:
        "../scripts/scan_depth_table.py"


# --- The pileup tables: what each engine stored, read from its kept files ------
# One job per capture reads each matrix of each engine that ran, for each barcode
# set, once, and writes the tables of pileup_table_outputs() (rules/common.smk;
# columns in workflow/schemas/qc_columns.tsv, layout in docs/qc_tables.md). It
# reads kept outputs only: the matrices, cellSNP.base.vcf.gz, cellSNP.samples.tsv,
# variants.vcf, barcodes.tsv and popscle's merged pileup.{var,cel,plp}.gz, never a
# temporary file. A table added to QC_PILEUP_TABLES is one more output of the same
# pass, so on a finished tree this rule runs again once per capture (it reads every
# matrix again and rewrites the tables it wrote before) and no pileup rule does.


# The kept files the rule reads, by engine: {input name after the engine: file}.
PILEUP_TABLE_FILES = {
    "cellsnp": {
        "base": "cellSNP.base.vcf.gz",
        "samples": "cellSNP.samples.tsv",
        "dp": "cellSNP.tag.DP.mtx",
        "ad": "cellSNP.tag.AD.mtx",
        "oth": "cellSNP.tag.OTH.mtx",
    },
    "popscle": {"var": "pileup.var.gz", "cel": "pileup.cel.gz", "plp": "pileup.plp.gz"},
    "souporcell": {
        "variants": "variants.vcf",
        "barcodes": "barcodes.tsv",
        "ref": "ref.mtx",
        "alt": "alt.mtx",
    },
}


def _pileup_table_inputs(wildcards):
    """The engine outputs of this capture, named <set prefix><engine>_<file>
    (the empties set's prefix is empties_)."""
    cid = wildcards.capture_id
    plat = captures.loc[cid, "platform"]
    ran = []  # (name prefix, results root, engine)
    if "empties" in barcode_sets:
        ran.append(("empties_", out_dir / "empties", "cellsnp"))
    if "cells" in barcode_sets:
        if "cellsnp" in engines:
            ran.append(("", out_dir, "cellsnp"))
        if "popscle" in engines and plat in _popscle_platforms:
            ran.append(("", out_dir, "popscle"))
        if "souporcell" in engines and plat in _souporcell_platforms:
            ran.append(("", out_dir, "souporcell"))
    files = {}
    for prefix, root, engine in ran:
        for name, f in PILEUP_TABLE_FILES[engine].items():
            files["{}{}_{}".format(prefix, engine, name)] = str(
                root / engine / plat / cid / f
            )
    return files


rule collect_pileup_tables:
    input:
        unpack(_pileup_table_inputs),
    output:
        **pileup_table_outputs("{platform}", "{capture_id}"),
    log:
        logs / "qc/{platform}/{capture_id}/pileup_tables.log",
    script:
        "../scripts/collect_pileup_tables.py"
