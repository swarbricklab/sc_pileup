# qc.smk — additive summary QC metrics for the pileup outputs.
#
# Goal-1 / downstream-neutral: these rules only READ the engines' existing
# outputs and emit CSV summaries; they add nothing to, and change nothing in,
# the pileup data the demux/somatic stages consume. Gated by `qc:` in config
# (default on). Cohort CSV: one row per capture x engine x barcode_set
# (`cells`, plus `empties` -- cellsnp only -- when barcode_sets includes it).
# The per-capture QC tables (docs/qc_tables.md) follow the metrics rules.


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
