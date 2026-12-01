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


qc_table("panel_records.pileup.tsv.gz", "panel_records")
qc_table("panel_samples.pileup.tsv", "panel_samples")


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


def _scan_depth_here(capture_id, platform):
    """True for a capture that gets the scan-depth files, as pileup_targets()
    requests them: qc_scan_depth is on and the souporcell engine runs for it
    in the cells set."""
    return (
        qc_scan_depth
        and "cells" in barcode_sets
        and "souporcell" in engines
        and platform in _souporcell_platforms
    )


qc_table(
    "panel_records.pileup.scan.tsv.gz",
    "panel_records_with_depth",
    when=_scan_depth_here,
)
qc_file("panel_records.pileup.scan.json", when=_scan_depth_here)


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
# Each table is also declared with qc_table(), before the rule.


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


qc_table("matrices.pileup.tsv", "engine_matrices", barcode_sets=("cells", "empties"))
qc_table(
    "cells.pileup.tsv.gz",
    {"cells": "predemux_cells", "empties": "empties"},
    barcode_sets=("cells", "empties"),
)


rule collect_pileup_tables:
    input:
        unpack(_pileup_table_inputs),
    output:
        **pileup_table_outputs("{platform}", "{capture_id}"),
    log:
        logs / "qc/{platform}/{capture_id}/pileup_tables.log",
    script:
        "../scripts/collect_pileup_tables.py"


# --- The run record: what this QC run is, and what it read --------------------
# run.json per capture (docs/qc_tables.md, "The run record"), in two parts kept
# apart. The collector: the module's commit, read at run time from its own
# checkout, the consumer's commit (config consumer_commit, read at run time) and
# the config as resolved here for the capture. The products: the site VCF's
# digests from panel.pileup.json and the ##contig lines of its header, the BAM's
# header, and for each barcode set and each engine with kept outputs the digest
# and line count of every file, its axes, and the producer's facts where a kept
# log gives them. A log is read by its path when it exists and is not an input,
# so a tree without logs (a copy tracked by DVC) plans nothing for it and its
# record says unavailable_in_source_run. Every file read is a kept output: no
# temp() file of an engine rule.
def _engines_here(platform, barcode_set):
    """The engines with kept outputs for a capture of this platform in this
    barcode set, as pileup_targets() requests them."""
    if barcode_set == "empties":
        return ["cellsnp"]
    return [
        e
        for e in engines
        if e == "cellsnp"
        or (e == "popscle" and platform in _popscle_platforms)
        or (e == "souporcell" and platform in _souporcell_platforms)
    ]


def _filled(patterns, platform, capture_id, **more):
    """The rules' own output and log patterns, filled for one capture."""
    return [
        p
        for pattern in patterns
        for p in expand(str(pattern), platform=platform, capture_id=capture_id, **more)
    ]


def _engine_spec(engine, barcode_set, platform, capture_id):
    """An engine's kept files in one barcode set, by role, and its logs, from
    the engine rules' own output and log declarations."""

    def fill(*patterns, **more):
        return _filled(patterns, platform, capture_id, **more)

    if engine == "cellsnp":
        r = (
            rules.cellsnp_pileup_empties
            if barcode_set == "empties"
            else rules.cellsnp_pileup
        )
        o = r.output
        return {
            "files": fill(o.base, o.samples, o.ad, o.dp, o.oth),
            "rows": fill(o.base)[0],
            "barcodes": fill(o.samples)[0],
            "matrices": fill(o.ad, o.dp, o.oth),
            "logs": fill(r.log[0]),
        }
    if engine == "souporcell":
        o = rules.souporcell_vartrix.output
        return {
            "files": fill(o.variants, o.barcodes, o.ref, o.alt),
            "rows": fill(o.variants)[0],
            "barcodes": fill(o.barcodes)[0],
            "matrices": fill(o.ref, o.alt),
            "logs": fill(
                rules.souporcell_covered_variants.log[0],
                rules.souporcell_vartrix.log[0],
            ),
        }
    cel = fill(rules.merge_cel.output.cel)[0]
    var = fill(rules.merge_var.output.var)[0]
    return {
        "files": [var, cel]
        + fill(rules.merge_plp.output.plp, rules.merge_umi.output.umi),
        "rows": var,
        "barcodes": cel,
        "matrices": [],
        "logs": fill(rules.dsc_pileup_by_chromosome.log[0], chrom=chromosomes),
    }


def _run_record_config(wildcards):
    """The config as this run resolves it for the capture: what the collector
    ran with, not a fact about the run that made the engine outputs. Paths are
    written as configured."""
    cid, plat = wildcards.capture_id, wildcards.platform
    p = config["params"]
    cs = p["cellsnp_lite"]
    so = p.get("souporcell", {})
    ps = p["popscle"]
    rf = p.get("read_filter") or {}
    here = _engines_here(plat, "cells")
    parameters = {}
    if "cellsnp" in here or "empties" in barcode_sets:
        parameters["cellsnp"] = {
            "minMAF": cs["minMAF"],
            "minCOUNT": cs["minCOUNT"],
            "min_mapq": cellsnp_platform_param("min_mapq")(wildcards),
            "min_len": cellsnp_platform_param("min_len")(wildcards),
            "platform_args": cellsnp_extra(wildcards),
            "read_filter": {"max_nM": rf.get("max_nM"), "max_NH": rf.get("max_NH")},
            "bam": "read_filtered_copy" if read_filter_expr else "capture_bam",
        }
    if "souporcell" in here:
        parameters["souporcell"] = {
            k: so.get(k) for k in ("skip_remap", "min_cov", "max_cov", "mapq", "extra")
        }
        parameters["souporcell"]["bam"] = (
            "capture_bam" if _skip_remap() else "remapped_bam"
        )
        parameters["souporcell"]["scan_image"] = SAMTOOLS_DEPTH_CONTAINER
    if "popscle" in here:
        parameters["popscle"] = {
            k: ps.get(k) for k in ("min_mq", "min_bq", "cap_bq", "excl_flag", "extra")
        }
        parameters["popscle"]["bam"] = "capture_bam"
    if "empties" in barcode_sets:
        parameters["empties"] = {
            "umi_window": p.get("empties", {}).get("umi_window", [10, 100])
        }
    kind = panel_kind(cid)
    return {
        "engines": here,
        "barcode_sets": list(barcode_sets),
        "panel_kind": kind,
        "somatic_non_snv": _somatic_non_snv if kind == "somatic" else "",
        "panel": {
            "build_in_workflow": _panel_build,
            "informative": _panel_informative,
            "common_sites": _panel_common,
        },
        "inputs": {
            "bam": str(captures.loc[cid, "bam"]),
            "barcodes": str(captures.loc[cid, "barcodes"]),
            "sites_vcf": raw_sites_vcf(wildcards),
            "sites_vcf_piled": sites_vcf_input(wildcards),
        },
        "parameters": parameters,
        "containers": dict(config["containers"]),
    }


def _bam_object_id(capture_id):
    """captures.csv's optional bam_object_id, as given, or "" without one."""
    if "bam_object_id" not in captures.columns:
        return ""
    v = captures.loc[capture_id, "bam_object_id"]
    return "" if pd.isna(v) else str(v).strip()


def _run_record_sets(wildcards):
    """{barcode set: its barcode list, and its engines' files and logs}."""
    cid, plat = wildcards.capture_id, wildcards.platform
    sets = {}
    if "cells" in barcode_sets:
        sets["cells"] = {
            "source": "captures_csv",
            "barcode_list": str(captures.loc[cid, "barcodes"]),
            "engines": {
                e: _engine_spec(e, "cells", plat, cid)
                for e in _engines_here(plat, "cells")
            },
        }
    if "empties" in barcode_sets:
        sets["empties"] = {
            "source": "select_empty_barcodes",
            "barcode_list": expand(
                str(rules.select_empty_barcodes.output.barcodes), capture_id=cid
            )[0],
            "engines": {"cellsnp": _engine_spec("cellsnp", "empties", plat, cid)},
            # What the selection's facts are read from besides its two tables
            # (rule qc_empties_selection): the selector's summary.csv, the raw
            # matrix and the capture's list.
            "selection": {
                "summary": expand(
                    str(rules.select_empty_barcodes.output.summary), capture_id=cid
                )[0],
                "raw_matrix": raw_matrix_input(wildcards),
                "barcode_list": str(captures.loc[cid, "barcodes"]),
            },
        }
    return sets


def _run_record_spec(wildcards):
    return {
        "config": _run_record_config(wildcards),
        "barcode_sets": _run_record_sets(wildcards),
        "tables": [
            list(t) for t in qc_tables(wildcards.capture_id, wildcards.platform)
        ],
        "qc_files": [
            list(f) for f in qc_files(wildcards.capture_id, wildcards.platform)
        ],
        "bam_object_id": _bam_object_id(wildcards.capture_id),
    }


def _run_record_inputs(wildcards):
    """Every file the run record reads, all kept outputs. Logs are not inputs."""
    cid, plat = wildcards.capture_id, wildcards.platform
    sets = _run_record_sets(wildcards)
    return {
        "panel": qc_path(plat, cid, "panel.pileup.json"),
        "panel_records": qc_path(plat, cid, "panel_records.pileup.tsv.gz"),
        "sites_vcf": sites_vcf_input(wildcards),
        "bam_header": qc_path(plat, cid, "bam_header.sam"),
        "barcode_lists": [s["barcode_list"] for s in sets.values()],
        "selection": [
            f for s in sets.values() for f in s.get("selection", {}).values()
        ],
        "products": [
            f for s in sets.values() for e in s["engines"].values() for f in e["files"]
        ],
        "tables": [path for _, _, path in qc_tables(cid, plat)],
        "qc_files": [path for _, path in qc_files(cid, plat)],
    }


# The BAM's header only, for its digest and contig order: no read is read. The
# @PG line samtools would add names the BAM's path, so it is left out.
rule qc_bam_header:
    input:
        bam=lookup("bam"),
    output:
        temp(qc_path("{platform}", "{capture_id}", "bam_header.sam")),
    log:
        logs / "qc/{platform}/{capture_id}/bam_header.log",
    container:
        config["containers"]["samtools"]
    shell:
        "samtools view -H --no-PG {input.bam} >{output} 2>{log}"


rule qc_run_record:
    input:
        unpack(_run_record_inputs),
    output:
        qc_path("{platform}", "{capture_id}", "run.json"),
    log:
        logs / "qc/{platform}/{capture_id}/run_record.log",
    params:
        record=_run_record_spec,
    script:
        "../scripts/qc_run_record.py"


# --- The row map: each engine row's route back to the panel -------------------
# rows.pileup.tsv.gz per capture and barcode set (docs/qc_tables.md, "The row
# map"): one row per row of each engine's site file, with the panel record it is
# where a walk in panel order resolves it, its candidate parents and a mapping
# status. It reads the engines' kept site files and the panel table, and for the
# souporcell engine the site VCF too, since variants.vcf is matched on whole
# records. Its counts by status go into run.json.
qc_table("rows.pileup.tsv.gz", "engine_rows", barcode_sets=("cells", "empties"))


def _row_map_inputs(wildcards, barcode_set):
    """The panel files, each engine's site file in this barcode set, and the
    site VCF when the souporcell engine's rows are matched on whole records."""
    cid, plat = wildcards.capture_id, wildcards.platform
    files = {
        "panel": qc_path(plat, cid, "panel.pileup.json"),
        "panel_records": qc_path(plat, cid, "panel_records.pileup.tsv.gz"),
    }
    for e in _engines_here(plat, barcode_set):
        files[e] = _engine_spec(e, barcode_set, plat, cid)["rows"]
    if "souporcell" in files:
        files["vcf"] = sites_vcf_input(wildcards)
    return files


def _row_map_cells(wildcards):
    return _row_map_inputs(wildcards, "cells")


def _row_map_empties(wildcards):
    return _row_map_inputs(wildcards, "empties")


rule qc_row_map:
    input:
        unpack(_row_map_cells),
    output:
        qc_path("{platform}", "{capture_id}", "rows.pileup.tsv.gz"),
    log:
        logs / "qc/{platform}/{capture_id}/row_map.log",
    script:
        "../scripts/qc_row_map.py"


use rule qc_row_map as qc_row_map_empties with:
    input:
        unpack(_row_map_empties),
    output:
        qc_path("{platform}", "{capture_id}", "rows.pileup.tsv.gz", "empties"),
    log:
        logs / "qc/{platform}/{capture_id}/empties/row_map.log",


# --- The empties set: how its barcodes were chosen ----------------------------
# select_empty_barcodes (rules/empties.smk) keeps the selected list and a
# one-row summary.csv with the window it used, and discards every barcode's UMI
# total. This rule reads what the selector read (the capture's raw matrix and
# barcode list) and its summary.csv, counts each barcode's gene-expression UMIs
# again in the same way, and writes two tables in the capture's empties/ QC
# folder (docs/qc_tables.md). The window comes from summary.csv, so the tables
# describe the selection that was made; the config's window is in run.json's
# collector. The run record reads both tables and writes the selection's facts
# and checks under products.barcode_sets.empties.selection. The rule writes
# nothing beside the selector, so the selector and the empties pileup are not
# planned again.
qc_table(
    "droplets.pileup.empties.tsv.gz",
    "raw_matrix_from_lower_bound",
    barcode_sets=("empties",),
)
qc_table(
    "umi_bins.pileup.empties.tsv", "raw_matrix_umi_bins", barcode_sets=("empties",)
)


rule qc_empties_selection:
    input:
        raw_matrix=raw_matrix_input,
        cell_barcodes=lookup("barcodes"),
        summary=rules.select_empty_barcodes.output.summary,
    output:
        droplets=qc_path(
            "{platform}", "{capture_id}", "droplets.pileup.empties.tsv.gz", "empties"
        ),
        umi_bins=qc_path(
            "{platform}", "{capture_id}", "umi_bins.pileup.empties.tsv", "empties"
        ),
    log:
        logs / "qc/{platform}/{capture_id}/empties/selection.log",
    script:
        "../scripts/qc_empties_selection.py"
