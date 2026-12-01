# sc_pileup

[![DOI](https://zenodo.org/badge/1351117924.svg)](https://doi.org/10.5281/zenodo.23657342)
[![CI](https://github.com/swarbricklab/sc_pileup/actions/workflows/ci.yml/badge.svg)](https://github.com/swarbricklab/sc_pileup/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.32.0-brightgreen.svg)](https://snakemake.github.io)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Code style: snakefmt](https://img.shields.io/badge/code%20style-snakefmt-000000.svg)](https://github.com/snakemake/snakefmt)
[![WorkflowHub](https://img.shields.io/badge/WorkflowHub-2361-14b8a6.svg)](https://workflowhub.eu/workflows/2361)

A small, reusable Snakemake workflow that turns single-cell BAMs into **per-cell
REF/ALT count matrices** at a configurable set of sites. It factors the
expensive, deterministic *pileup* out of the *assignment* step so that:

- **genotype demux** (vireo / demuxlet / freemuxlet / souporcell in `snp_demux`)
  can be re-run and re-tuned cheaply, resuming from saved pileups instead of
  re-reading BAMs;
- the same matrices feed **malignant-cell / clonal** analyses — somatic-variant
  detection (Track A), allelic imbalance in CNV/LOH regions (Track B), and
  `cardelino` — when pointed at a somatic / CNV-region site VCF.

Design rationale and the wider plan (WGS+microarray panel, demux improvements,
cardelino) live in [`docs/design_pileup_stage.md`](docs/design_pileup_stage.md).

## The abstraction

```
pileup(bam, barcodes, platform, sites_vcf) -> per-cell REF/ALT counts at sites
```

The pileup is **genotype-free**: it tallies every barcode at every site,
irrespective of donor. Donor subsetting / assignment happens downstream. So the
only sample sheet is `config/captures.csv` (one row per capture); no per-donor
genotype wrangling lives here.

## Engines

| engine | tool | output | consumers | platforms |
|---|---|---|---|---|
| `cellsnp` | cellSNP-lite | MEX: `cellSNP.base.vcf.gz`, `cellSNP.samples.tsv`, `cellSNP.tag.{AD,DP,OTH}.mtx` | vireo, Track B, cardelino | short, long* |
| `popscle` | popscle `dsc-pileup` | `pileup.{cel,var,plp,umi}.gz` | demuxlet **and** freemuxlet (shared) | short |
| `souporcell` | minimap2 + vartrix | `ref.mtx`, `alt.mtx`, `variants.vcf` | souporcell clustering | short |

Outputs are written under `results/<engine>/<platform>/<capture_id>/` so
short- and long-read pileups of the same capture coexist and can be merged
per cell downstream. A non-default barcode set mirrors that layout under its
own root, e.g. `results/empties/cellsnp/<platform>/<capture_id>/`, so it never
nests inside the cells outputs (see *Soup pileups* below).

A summary QC pass (`qc: true`, default) also writes per-capture and cohort
coverage metrics as CSV under `results/qc/` — `cohort_metrics.csv` has one row per
capture × engine × `barcode_set` (cells, sites, covered sites, total depth, ALT
fraction, …). With soup pileups on (`barcode_sets: [cells, empties]`) each capture
gets an extra cellsnp `empties` row, plus a `umis_per_barcode_median` column, so a
capture with too few empties or too little soup coverage shows up early. It
only *reads* the pileup outputs, so it changes nothing downstream. See
[`workflow/rules/qc.smk`](workflow/rules/qc.smk).

Per-capture QC tables go under `<outs.qc>/<platform>/<capture_id>/` (`outs.qc`
defaults to `<outs.root>/qc`), tab-separated, with every column declared in
[`workflow/schemas/qc_columns.tsv`](workflow/schemas/qc_columns.tsv).
[`docs/qc_tables.md`](docs/qc_tables.md) gives their layout and format, the
shared code that writes them and the checks that guard them. Rule
`collect_pileup_tables` reads each capture's matrices once and writes
`matrices.pileup.tsv`, whether each engine file agrees with its own size line,
with the engine's site and barcode files and with its sibling files, and
`cells.pileup.tsv.gz`, the sites and molecules each barcode holds by allele in
each engine.

The panel tables describe the site VCF each capture piles at, read from that VCF
alone: one row per record (`panel_records.pileup.tsv.gz`) and one per VCF sample
column (`panel_samples.pileup.tsv`). Each record is classed by its samples'
genotypes (all 0/0, all 0/1, all 1/1, polymorphic, incomplete or another
genotype). Where every sample shares one genotype the class states it for each
of them, and with one sample it is that sample's genotype. No genotype matrix
and no per-sample genotype column is written, and a VCF column is a
`panel_sample`, not a `donor_id`. The QC folder therefore needs the same access
as the panel VCF, and `outs.qc` can put it elsewhere. The souporcell engine's
`variants.vcf` already carries every panel sample's genotypes in the output
tree, while a tree of cellsnp or popscle alone held nothing derived from
genotypes before these tables.

`qc_scan_depth: true` (default `false`) adds `panel_records.pileup.scan.tsv.gz`
there for each capture the souporcell engine runs on: the read depth the
covered-variant scan tests for each panel record, which the scan deletes, the
depth at the record's own bases, and a check that the table rebuilds
`variants.vcf`. It reads the BAM again, so it is not part of `qc: true`.

Each capture's run record, `run.json` in the same folder, says what the QC run
is (the module's commit, an optional `consumer_commit` and the config as
resolved) and what it read: the site VCF's digests, the BAM's header, and the
digest and line count of every kept engine file with its row and barcode axes.
It states an engine's version, options or BAM only where a kept log gives them,
and `unavailable_in_source_run` otherwise. An optional `bam_object_id` column
of `captures.csv` (an id of the BAM's content, such as its DVC md5) is written
as given. See [`docs/qc_tables.md`](docs/qc_tables.md), "The run record".

The row map, `rows.pileup.tsv.gz` (and `empties/rows.pileup.tsv.gz`), has one
row per row of each engine's site file (`cellSNP.base.vcf.gz`, `variants.vcf`,
`pileup.var.gz`) with the panel record it is, the number it could be and a
`mapping_status` (`unique`, `repeated_emission`, `one_of_identical_alleles`,
`not_in_panel`, `out_of_order`). A sum by panel record, or a join of two
engines, takes `unique` rows only. See
[`docs/qc_tables.md`](docs/qc_tables.md), "The row map".

### Somatic site panels (`panel_kind: somatic`)

Pointing the engines at a somatic (Track A) site VCF instead of a germline demux
panel? Set `panel_kind: somatic` (globally, or per capture with a `panel_kind`
column in `captures.csv`). Two guards then apply:

- The germline-only panel settings `panel.build_in_workflow`,
  `panel.informative` and `panel.common_sites` are refused at DAG build.
  `panel.informative` keeps only sites polymorphic among the pool's genotypes
  and `panel.common_sites` restricts to a common-SNP backbone, so either would
  silently delete most somatic sites. Both act only on the panel that
  `panel.build_in_workflow` cuts from `deps.sites_vcf`. Without
  `panel.build_in_workflow` the engines read the VCF named by a `sites_vcf`
  column or by `deps.sites_vcf` directly, and neither filter touches it. The
  refusal applies in every mode, and `panel.informative` defaults to true, so a
  somatic run sets it to false even when it piles at a given VCF.
- Before piling up, the site VCF's records are classified. cellSNP-lite piles up
  biallelic SNVs only, so indels, MNVs, multiallelic and symbolic records only
  inflate the apparent "unreachable" fraction. Their counts go to the log and to
  `results/sites/<capture_id>/site_types.tsv`. With `somatic.non_snv: warn` (the
  default) they're kept. With `drop`, the engines pile at a biallelic-SNV subset,
  `results/sites/<capture_id>/biallelic_snv.vcf.gz`.

Germline captures (the default) never reach these rules, so their DAG and
outputs are unchanged.

### Optional nM/NH read pre-filter (`params.read_filter`)

cellSNP-lite admits reads on MAPQ and mapped length only. For somatic sites,
where the signal is often 1–2 UMIs per cell, multi-mismatch and multi-mapping
reads are a meaningful share of false ALT counts. Setting
`params.read_filter: {max_nM: 5, max_NH: 1}` (SComatic's scRNA recommendation;
default off) inserts a `samtools view -e` pass whose temporary output cellsnp
reads instead of the original BAM. Reads that lack the tag, such as minimap2
long-read alignments, are kept. popscle and souporcell are unaffected. The
log (`logs/read_filter/<platform>/<capture>.log`) records reads in/out and how
many reads lack each capped tag, and warns when no read carries it (that cap is
then inert). In Cell Ranger BAMs `nM` is often absent on most reads, leaving
`NH` to do most of the work.

cellSNP-lite also has **no base-quality floor** (popscle is the only engine with
one). Base-quality masking is deliberately not done here: its effect is measured
downstream by per-site QC in `somatifind`.

### Soup (empty-droplet) pileups

Genotyping the ambient "soup" gives each capture's soup donor composition. It's
needed to scale genotype-detected cross-donor contamination up to total
contamination, and it grounds SoupX/CellBender parameters. The first step,
`select_empty_barcodes`, picks the empty droplets per capture. These are
barcodes in the Cell Ranger **raw** matrix (a `raw_matrix` column in
`captures.csv` pointing at `raw_feature_bc_matrix/`) that were not called as
cells and whose Gene Expression UMI total lies in `params.empties.umi_window`
(default `[10, 100]`; the rationale is in `config/config.yaml`). It writes
`results/empties/selection/<capture_id>/barcodes.tsv.gz` and `summary.csv`
(`n_selected`, UMI quantiles, the window used). Everything about the empties set
lives under `results/empties/` (and `logs/empties/`), never inside the cells
output. The rule runs only when its outputs are requested. Under `qc: true`,
rule `qc_empties_selection` records that choice in
`<outs.qc>/<platform>/<capture_id>/empties/`: the UMIs of every barcode from the
window's lower bound up and every barcode by UMI bin, with the window the
selector used. The capture's `run.json` then holds the window's share of the
UMIs outside the list and checks against the selector's files, beside the
selected list's digest and its check against the empties pileup
([`docs/qc_tables.md`](docs/qc_tables.md)).

To pile up the soup, set `barcode_sets: [cells, empties]` (default `[cells]`).
The `empties` set runs the **cellsnp engine only** (popscle and souporcell
aren't needed for soup genotyping) over those barcodes, writing a normal
cellSNP MEX to `results/empties/cellsnp/<platform>/<capture_id>/` (log:
`logs/empties/cellsnp/<platform>/<capture_id>.log`). The `cells`
outputs stay exactly where they were, so `snp_demux` and other consumers are
unaffected.

\* **Long-read (PacBio) note.** Full-length HiFi reads cover the whole transcript
body, not just the 3′ end, so many more exonic somatic sites become observable —
this is the main reason the malignant-detection direction is worth pursuing. The
`platform` dimension is wired through the config and output layout, but the
long-read pileup parameters (splice-aware handling, UMI semantics, SNV-preferring
site QC) are **placeholders to be tuned against real PacBio single-cell BAMs**
(`params.cellsnp_lite.platform_args.long`, and the per-platform `--minMAPQ` /
`--minLEN` in `params.cellsnp_lite.platform_params.long`). MAPQ means different
things to the two aligners: STAR (Cell Ranger) writes 255 for unique alignments
and ≤3 for multimappers, so the global `min_mapq: 20` just means "unique", while
minimap2's MAPQ is a graded 0–60 confidence. See the comments in
`config/config.yaml`. `popscle` and `souporcell` are
short-read only for now.

## Tools

Each engine wraps a well-established single-cell genotyping tool, each run in its
own focused container (public biocontainers / the souporcell image; see
`config.yaml` `containers:`). The cellsnp, popscle, samtools and bcftools images
carry the versions the original all-in-one `Demuxafy.sif` shipped. Two images
differ from it. The souporcell image carries vartrix 1.1.22, minimap2 2.26 and
samtools 1.9, where `Demuxafy.sif` carries vartrix 1.1.3, minimap2 2.7 and
samtools 1.15. The souporcell engine's covered-variant scan runs in
`containers.samtools_depth` (optional; samtools 1.22 by default) and writes the
same records as souporcell's samtools 1.9 + bedtools pass. samtools 1.15 gives
the same output 11 to 38 times more slowly on panels of about 200,000 sites and
13 per cent more slowly on a 6-million-site panel; 1.16 to 1.21 were not timed:

1. **cellSNP-lite** — the `cellsnp` engine; per-cell REF/ALT/OTH pileup at the
   site VCF. [docs](https://cellsnp-lite.readthedocs.io/) | [paper](https://doi.org/10.1093/bioinformatics/btab358) | [GitHub](https://github.com/single-cell-genetics/cellSNP-lite)
2. **popscle** (`dsc-pileup`) — one shared pileup that feeds **both** demuxlet and
   freemuxlet downstream. [demuxlet paper](https://www.nature.com/articles/nbt.4042) | [GitHub](https://github.com/statgen/popscle)
3. **souporcell** — genotype-free clustering prep: [minimap2](https://github.com/lh3/minimap2)
   remap (optional) then [vartrix](https://github.com/10XGenomics/vartrix) counts
   → `ref.mtx` / `alt.mtx`. [paper](https://www.nature.com/articles/s41592-020-0820-1) | [GitHub](https://github.com/wheaton5/souporcell)

Downstream these matrices are consumed by vireo / demuxlet / freemuxlet /
souporcell in [`snp_demux`](https://github.com/swarbricklab/snp_demux).

## Workflow

All three engines start from the same inputs — a BAM + barcode list (per
`captures.csv`) and a **site VCF** (either `deps.sites_vcf`, or a per-pool
`informative.vcf.gz` built on the fly by the optional `informative_panel` rule).

```mermaid
flowchart TB
    BAM["BAM + barcodes<br/><i>captures.csv</i>"]
    VCF["site VCF<br/><i>deps.sites_vcf / informative_panel</i>"]

    BAM --> CS["cellsnp_pileup<br/><i>cellSNP-lite</i>"]
    VCF --> CS
    CS --> O1["cellSNP.base.vcf.gz · samples.tsv<br/>tag.AD/DP/OTH.mtx<br/>→ vireo · cardelino · Track B"]

    BAM --> SPL["split_bam / split_vcf<br/>by chromosome"]
    VCF --> SPL
    SPL --> DSC["dsc_pileup_by_chromosome<br/><i>popscle</i>"]
    DSC --> MRG["merge_cel · merge_var<br/>wrangle+merge_plp · _umi"]
    MRG --> O2["pileup.cel/var/plp/umi.gz<br/>→ demuxlet + freemuxlet"]

    BAM --> RMP["souporcell_remap<br/><i>optional; skip_remap default</i>"]
    RMP --> COV["souporcell_covered_variants"]
    VCF --> COV
    COV --> VT["souporcell_vartrix<br/><i>vartrix</i>"]
    VT --> O3["ref.mtx · alt.mtx · variants.vcf<br/>→ souporcell clustering"]
```

With `skip_remap` (the default) the `souporcell_remap` minimap2 step is skipped
and vartrix counts directly on the original cellranger BAM — validated to be a
no-op for the covered-site matrices.

## Contributions

The pileup rules were factored out of, and are heavily indebted to,
[`swarbricklab/snp_demux`](https://github.com/swarbricklab/snp_demux)
(`rules/vireo.smk` cellSNP, `rules/demuxlet.smk`/`freemuxlet.smk` dsc-pileup,
`rules/split.smk`, and `scripts/{merge_cel,merge_var,wrangle_plp,wrangle_umi}.py`),
then reviewed and generalised. The souporcell prep rules are lifted from
[`souporcell_pipeline.py`](https://github.com/wheaton5/souporcell) (renamer →
minimap2 → retag → covered-variant depth filter → vartrix).

`snp_demux` is itself a simplification and refactoring of the
[demuxafy](https://github.com/swarbricklab/demuxafy) workflow developed by
[Daniel Roden](https://github.com/dlroden) and
[Beata Kiedik](https://github.com/BeataKiedik), which in turn wraps the
[Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/index.html)
package and tools developed by [Drew Neavin](https://github.com/drneavin) at the
Powell Lab.

Key changes vs the `snp_demux` originals: outputs are no longer `temp()`; the
site VCF is generic; the redundant demuxlet/freemuxlet pileups are merged into
one; genotype-free (no `--sm-list`); platform-aware paths. See the header
comments in each rule file.

## Quickstart

1. Edit `config/config.yaml`: point `deps.sites_vcf` at a bgzipped+indexed VCF
   (GRCh38, matching the BAMs), choose `engines`, and set the cellsnp `minMAF`/
   `minCOUNT` for your purpose (germline panel: `0.01`/`10`; targeted somatic:
   `0`/`1`).
2. Fill `config/captures.csv`: `capture_id,platform,bam,barcodes`.
3. Containers are pulled automatically from the `containers:` refs in
   `config.yaml` (public biocontainers + the souporcell image). Run with
   `--use-singularity`; `run.sh` already does on NCI.
4. Dry run, then run:
   ```bash
   ./run.sh -n          # dry run
   ./run.sh -c 32       # local
   ```

## Testing

A small, self-contained reproducibility test exercises **all three engines** on a
public fixture:

- `.tests/integration/data/` (DVC-tracked) — Demuxafy's public OneK1K 14-donor PBMC pool
  (`TestData4PipelineSmall`, Neavin et al.), subsampled to 10% of reads and
  chr-renamed, plus the 14-donor genotyped site VCF. Regenerate with
  [`.tests/integration/make_test_fixtures.sh`](.tests/integration/make_test_fixtures.sh), which documents the
  provenance. cellSNP/popscle use only the positions; the genotypes flow through to
  souporcell + downstream snp_demux.
- `.tests/integration/golden/` (DVC-tracked) — the expected pileup outputs.
- Run it:
  ```bash
  dvc pull                # fetch .tests/integration/data + .tests/integration/golden
  ./run_test.sh --check   # run all three engines, content-compare to the golden
  ```
  [`.tests/integration/compare_golden.py`](.tests/integration/compare_golden.py) compares *content*
  (decompressing `.gz`, ignoring VCF headers, reading `.json` with the commit
  keys and the log digests left out) so gzip mtimes don't cause false
  diffs. CI (`.github/workflows/pr-validation.yml`) runs exactly this on the NCI
  qxub-runner for every PR. `--check` then runs
  [`.tests/unit/check_qc_tables.py`](.tests/unit/check_qc_tables.py) over the
  QC folder of the fixture config (`outs.qc`, by default `<outs.root>/qc`), which
  fails when the column dictionary lists tables and none is there.

Separately, fast **unit tests** cover individual rules on tiny synthetic fixtures
built from the text files in `.tests/unit/data/`. They run Snakemake with the
tools on `PATH` (snakemake 7.32, bcftools, samtools, htslib's `htsfile` and
`bgzip`, cellsnp-lite, pandas, pyyaml), need no containers or real data, and
run in GitHub CI (`ci.yml`). The test that compares the covered-variant scan
with souporcell's `samtools depth` + `bedtools` pipe also needs bedtools, and
is skipped without it:

```bash
python .tests/unit/test_workflow.py            # all
python .tests/unit/test_workflow.py somatic    # tests whose name matches
```

Three of them keep a later change from running a pileup again on a finished
capture. They build a fabricated finished tree of all three engines whose sheet
and config give the inputs as relative paths, with the BAM, the panel and the
barcode list as links into a cache folder, as a consumer's tree has them.

- On that tree, a dry run may plan only the QC rules (`QC_ALLOWED_RULES` in
  `.tests/unit/test_workflow.py`). A QC rule that is off by default also needs
  a config that switches it on in this test.
- Every other rule, by its text, and every file under `workflow/scripts/` or
  `tools/` that such a rule runs or reads, by its bytes, must match its digest
  in `.tests/unit/heavy_rules.tsv`.
- What Snakemake records of those rules' jobs after `snakemake --touch` under
  five configs must match its digest there too: each output's params, input
  files, shell command and container image, threads and resources left out,
  with the bytes of each repository file a job takes as an input. One config is
  the shipped `config/config.yaml` with only its paths filled in. Snakemake
  compares the params, input files and image of such a record with the current
  ones to decide whether to run a job again.

A QC rule that is costly to run again, such as `souporcell_scan_depth`, which
reads the BAM, is also listed in `QC_COSTLY_RULES`: the dry run may plan it, and
its text, the files it runs and its jobs, under configs that switch it on, are
digested like those of the other rules.

The fabricated outputs are newer than every checked-out file and the tree holds
no records, so the dry run cannot see a script that a checkout makes newer than
a consumer's outputs, or a changed param, input set or image. The digests stand
in for them. Snakemake also records each rule's code, which is Python bytecode
and differs between Python versions, so the rules' text is digested in its
place. A rule's digest ignores
comments outside its strings and changes of layout. Any other edit to its text
changes it, a log path included, although Snakemake runs nothing again for a log
path, threads or resources. The tests read the dry-run table and the record
files of Snakemake 7.32.4, so an upgrade can change every row. Update a row only
in a change that is meant to touch that rule, and say so in its pull request
(`python .tests/unit/test_workflow.py --heavy-rules` prints the rows as they are
now).

## Validation

The test above proves **determinism**. Separately, the pileup is validated for
**correctness** end-to-end: on the *full* OneK1K dataset, `sc_pileup → snp_demux`
reproduces the per-method demultiplexing numbers Neavin et al. publish for Demuxafy
(vireo/freemuxlet/souporcell). Details, comparison tables, and the one-off full-depth
run configs are in [`docs/validation.md`](docs/validation.md) (and the primary
write-up in `snp_demux: docs/validation/demuxafy_consistency.md`).
