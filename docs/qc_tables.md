# QC tables

The QC tables describe what each engine read and stored, one table per unit (a panel record, a stored row, a cell). They are written from kept outputs only, so adding one never runs a pileup again. This page gives their layout, their format, the column dictionary, the shared code that writes them and the checks that guard them.

## Where they go

- A capture's tables go in `<outs.qc>/<platform>/<capture_id>/`. `outs.qc` defaults to `<outs.root>/qc`, and a consumer that tracks the whole output folder can point it elsewhere (`qc_dir` in `workflow/rules/common.smk`).
- The tables of the `empties` barcode set sit in an `empties/` subfolder with the same file names.
- The metrics CSVs stay where they are, `<outs.root>/qc/<platform>/<capture_id>.metrics.csv` and `<outs.root>/qc/cohort_metrics.csv`, whatever `outs.qc` says.
- A file is named `<unit>.<module>[.<topic>].tsv[.gz]`, such as `cells.pileup.tsv.gz`. The topic names a second table on the same unit, such as `cells.pileup.by_class.tsv.gz`.

## Format

- Tab-separated UTF-8 text, one header line, lines ending in `\n`. A small table is `.tsv`. A large one is `.tsv.gz`, written with gzip mtime 0 and no file name in the gzip header.
- The key columns come first, with `capture_id` as column 1. No key is written twice and no key part is empty, with one exception below.
- Where a key part is a row number named for its file (`cellsnp_row`, `vartrix_row`, `popscle_snp_id`), the columns that can fill it share one key position: exactly one of them is filled on each row, the others are empty, and the dictionary gives them the same `key_position`. A reader takes the filled one. No other key part is ever empty. A table keyed by the engine's own file row has one key this way: `cellsnp_row` and `vartrix_row` share position 3, and each row fills the one of its engine.
- Rows are sorted by the key. An integer key part sorts as a number (record 2 before record 10), and text sorts in byte order.
- Ids are text: a sample named `0101` stays `0101`.
- A missing or inapplicable value is the empty string, never `NA`, `nan`, `None` or another word that pandas reads as missing by default (`n/a`, `#N/A` and others; `qc_schema.NA_WORDS` lists them). A column that copies a tool's own word unchanged ends in `_raw` and may hold a literal `NA` the tool wrote.
- No value holds a tab, a line break or a NUL character.
- Booleans are `true` and `false`. Counts start with `n_` and are integers within int64. Proportions start with `share_` and lie from 0 to 1. Floats have six significant figures, and -0.0 is written `0`.
- A column that names a tool says which kind: `pileup_engine` (`cellsnp`, `popscle`, `souporcell`), never a bare `engine`.
- A symmetric pair takes two key columns `<name>_1` and `<name>_2`, sorted so that `<name>_1` comes first.
- The digest of a `.tsv.gz` table is the sha256 of its decompressed content, since gzip's bytes differ between zlib builds. `qc_io.sha256_file` computes it.

## The column dictionary

`workflow/schemas/qc_columns.tsv` has one row per table and column. A table is written only with rows here, and every column of a table has one.

| Column | Holds |
|---|---|
| `table` | The file name without `.tsv[.gz]`, such as `cells.pileup` |
| `column` | The column name |
| `key_position` | 1, 2, ... for a key column, empty otherwise |
| `type` | `id`, `int`, `float`, `bool` or `category` |
| `unit` | The unit the value describes, such as `site`, `cell` or `capture` |
| `numerator` | What a count or share counts |
| `denominator` | What a share divides by |
| `blind_to` | What the value cannot see |
| `written_by` | The rule that writes it |
| `definition` | One sentence |
| `values` | The allowed words of a `category`, separated by `\|` |

A column's type follows its name. A key part named `*_idx`, `*_row`, `pos` or `popscle_snp_id` is `int`, an `n_` column is `int`, a `share_` column is `float`, and no key part is a `float`. Only file rows share a key position, and `capture_id`, where a table has it, is key position 1.

A `category` column lists its words in `values`. A column whose words are not fixed in advance is an `id`, and so is every `_raw` column, since it keeps a tool's own words.

## The tables

### The panel: `panel_records.pileup.tsv.gz`, `panel_samples.pileup.tsv`, `panel.pileup.json`

Every per-site table joins on `panel_record_idx`, the 1-based row of the VCF a capture's engines pile at (the resolved site VCF, or for a somatic capture under `somatic.non_snv: drop` its biallelic-SNV subset). These three files describe that VCF from the VCF alone, with no BAM and no matrix. Rule `qc_panel_axis` reads it with bcftools in `containers.bcftools` and writes three temporary files beside the tables, which only `qc_panel_records` reads. `qc_panel_records` writes the three files below. Both run for every capture under `qc: true`.

| File | Key | One row per | Holds |
|---|---|---|---|
| `panel_records.pileup.tsv.gz` | `capture_id`, `panel_record_idx` | record, in file order | The four allele columns, REF and ALT in upper case (several ALT stay comma-joined); `record_type` (the classes of `workflow/scripts/check_site_types.sh`); repeats at the position and of the allele; whether cellsnp-lite 1.2.2 loads the record and vartrix 1.1.22 scores it; the positions the covered-variant scan tests; the sample count, the called, missing and other samples, `genotype_class` and the one sample that differs from all the others |
| `panel_samples.pileup.tsv` | `capture_id`, `panel_sample_idx` | VCF sample column, in column order | `panel_sample` (the column name, not a `donor_id`); its count of 0/0, 0/1, 1/1, missing, half and other genotypes, and of filled `DS` and `GP` values |
| `panel.pileup.json` | | capture | The record and sample counts, the three panel digests below, the bcftools version that wrote the text they cover, the INFO and FORMAT tags the header declares, and the REF check |

**What the tables say about the samples.** No genotype matrix and no per-sample genotype column is written, but the tables still say this much:

- Where every sample is called with one genotype, `genotype_class` (`all_hom_ref`, `all_het`, `all_hom_alt`) states that genotype for each sample. With one sample column it is that sample's genotype at every called record.
- `private_panel_sample_idx` names the one sample whose genotype differs from all the others.
- `panel_sample` holds the VCF's column names, which in a consumer's panel are often donor ids.

The QC folder therefore needs the same access as the panel VCF. The souporcell engine's `variants.vcf` already carries every panel sample's genotypes in the same output tree, while an output tree of cellsnp or popscle alone held nothing derived from genotypes before these tables. `outs.qc` puts the QC tables in another folder.

**The genotype classes.** A sample is called at a record when its GT is diploid with alleles 0 and 1 only (0/0, 0/1 or 1/1, in either phase).

| `genotype_class` | Every sample called | The record |
|---|---|---|
| `all_hom_ref`, `all_het`, `all_hom_alt` | yes | all samples have that one genotype |
| `polymorphic` | yes | the samples differ |
| `incomplete` | no | a sample has a missing or half call, or the record's FORMAT has no GT |
| `other_genotype` | no | no call is missing, and one is haploid, polyploid or names allele 2 or more |

`n_samples_called`, `n_samples_missing` and `n_samples_other` sum to `n_samples`. A VCF with no sample column gives the same columns, with `n_samples` 0, the five genotype columns empty and `genotype_status` `no_genotypes_in_panel`, and a `panel_samples` table with a header and no row.

**Alleles and engines.** REF and ALT are written in upper case, and repeats are counted on that form, so the file's own case is not kept. `cellsnp_loadable` and `vartrix_scorable` follow the tools' code. cellsnp-lite skips a record whose REF has more than one base, that has more than one ALT, or whose ALT has more than one base, and does not list what it skipped (its log gives only the count it loaded). vartrix ignores a record with more than one ALT, or whose ALT holds a character outside `ATGCatgc`, and keeps an empty matrix row for it. Neither column sees the reads. `vartrix_scorable` does not see the reference bases vartrix adds on each side of the ALT (100 by `--padding`), where an N also makes vartrix ignore the record, nor a `--valid-chars` or `--padding` option passed through `params.souporcell.extra`.

**Digests.** The digests in `panel.pileup.json` are these commands, run in `containers.bcftools` as written:

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' VCF | sha256sum   # site_axis_sha256
bcftools query -l VCF | sha256sum                                # panel_samples_sha256, in column order
bcftools view -H VCF | sha256sum                                 # panel_records_sha256, sites and genotypes
```

- `site_axis_sha256` covers the four allele columns of every record in file order, in the file's own case. It does not see the genotypes or the sample columns, nor two records of one allele swapped, whose lines are equal.
- `panel_samples_sha256` covers the sample names in column order.
- `panel_records_sha256` covers every column of every record as bcftools prints it: the site, ID, QUAL, FILTER and INFO, and every FORMAT field of every sample.
- bcftools writes a record out again when it prints it, so two digests compare only under one bcftools version, which the file records beside them.
- The site-axis and records passes count their lines, and `qc_panel_axis` stops when either count differs from the record list it read.

**REF check.** It runs `bcftools norm --check-ref w` against `ref.souporcell.genome_fasta` when that file and its `.fai` exist, and counts the records whose REF differs from the FASTA (`ref_check_status` `checked`). It writes `no_reference` when there is no indexed FASTA, and `check_failed` when bcftools cannot check: one contig the FASTA lacks stops the check for the whole VCF. It changes nothing.

### The scan depth: `panel_records.pileup.scan.tsv.gz`, `panel_records.pileup.scan.json` (`qc_scan_depth: true`)

The souporcell engine's covered-variant scan (`souporcell_covered_variants`, `workflow/scripts/covered_variants.sh`) reads the read depth at the positions it tests for each panel record, keeps the records with a tested position where `min_cov <= reads < max_cov`, and deletes the depth. These files keep that depth, and the depth at each record's own bases, which the scan does not test. Rule `souporcell_scan_depth` runs the scan's own call, `samtools depth -d 0 -b`, in the scan's image, on the BAM and site VCF the scan reads, with its `min_cov` and `max_cov`. Rule `souporcell_scan_depth_table` writes the two files below from its output.

| File | Key | One row per | Holds |
|---|---|---|---|
| `panel_records.pileup.scan.tsv.gz` | `capture_id`, `panel_record_idx` | panel record with a reported depth position, in file order | The four allele columns as written; at the tested positions, the first one, the positions reported, the reads at the first, the least and greatest reads, the positions in range and the runs of them; at the own bases, the same counts |
| `panel_records.pileup.scan.json` | | capture | The record counts, the samtools version, `min_cov` and `max_cov` of this pass (`scan_depth_pass`), the self-check against `variants.vcf`, and the records a scan of the own bases would drop or add |

- **Which positions.** The scan tests a record at `POS-1 .. POS+len(REF)-2`, one base before the record: a SNV at chr1:1000 is judged by the reads at chr1:999. Positions below 1 are left out, so a record at POS 1 is tested from position 1 on, and at no position when its REF has one base (`scan_pos_first` is then 1 or empty). The record's own bases are `POS .. POS+len(REF)-1`. The scan writes a record once for each run of consecutive in-range tested positions, so a deletion can be written twice. `n_scan_runs` is that count, and 0 means the scan drops the record. The number of tested positions, `n_scan_pos`, is in `panel_records.pileup` at the same key.
- **The unit is reads.** samtools counts the reads of every barcode of the BAM, called cell or not, those with no corrected barcode included, except reads flagged unmapped, secondary, QC-failed or duplicate. It sets no minimum mapping or base quality. A read does not count at a base its alignment deletes or skips. These are reads, not UMIs: each read of a molecule counts unless Cell Ranger flagged it a duplicate.
- **Rows.** samtools reports a position inside the span of a counted read, from its first aligned base to its last. A record has a row when at least one of `POS-1 .. POS+len(REF)-1` is reported. A record with no row has no counted read spanning any of them, and the scan drops it. A record the scan cannot test (a symbolic first ALT such as `<DEL>`, or POS below 1) has no row either and is counted in the JSON as `n_records_not_testable`. The scan stops on such a record, so only a panel piled before the scan was replaced holds one; this rule counts it and goes on.
- **Empty against 0.** A depth column is empty where samtools reported no position: no counted read spans it, and the scan never finds it in range. It is 0 where only a deletion or a splice gap spans the position. `n_scan_pos_reported` and `n_own_pos_reported` are the status of the depth columns of their group: the least and greatest reads are empty exactly when the count is 0. `n_reads_scan_first` is also empty when the first tested position is not reported.
- **The self-check.** The JSON rebuilds the scan's output from the table: each record with `n_scan_runs` above 0, that many times, in panel order, against the record lines of the capture's `variants.vcf`, compared as whole lines, genotype columns included. It records the records expected and found, whether they are equal, and the first mismatches by CHROM, POS, REF and ALT with the names of the fields that differ (a sample column is named `sample columns`), so no genotype is copied into it. A failed check is a recorded value: the job does not fail. The JSON also holds how many records a scan of the own bases (kept once when one own base is in range) would drop from today's output or add to it.
- **The kept intermediate.** `souporcell_scan_depth` writes `panel_records.pileup.scan.depth.txt.gz` beside the table: five `#name<TAB>value` lines (`samtools_version`, `min_cov`, `max_cov`, `n_panel_records`, `n_records_not_testable`), a header line, and the table's rows without `capture_id`, bgzip-compressed. It is kept, so that a change to the table script runs that script again, not the BAM pass. It is about 50 to 60 MB for a 6-million-record panel and under 3 MB for a 202,699-record one, about nine tenths of the table's size. While the job runs, samtools' output sits beside it (10 to 12 million lines for a 6-million-record panel) and is removed on exit; a job killed outright leaves it there, as the scan leaves its own.
- **What the table step stops on.** It reads the allele and contig columns as text and the rest as integers, and writes through `qc_io.write_table`, so it stops where the scan does not: an allele or contig that reads as a missing value (`NA` and the other words the writer refuses), a POS written in hexadecimal (BusyBox awk in the samtools image reads `0x0c` as 12), and bytes in either VCF that are not UTF-8.
- **Cost and switch.** It reads each capture's BAM again with one CPU, which `qc: true` alone never does, so it has its own switch, `qc_scan_depth` (default `false`). The profile entries of the two rules in `profiles/workflow/config.yaml` give the measured time and memory. The rerun guard of the unit tests digests `souporcell_scan_depth` and its script (`QC_COSTLY_RULES`), so an edit to either shows there.

### The pileup tables: `matrices.pileup.tsv`, `cells.pileup.tsv.gz`

Rule `collect_pileup_tables` writes these tables for every capture under `qc: true`, one job per capture. For each barcode set that ran and each engine that ran for the capture, it reads every matrix once, in chunks of entries, and never makes a dense matrix. It reads kept outputs only: the matrices, `cellSNP.base.vcf.gz`, `cellSNP.samples.tsv`, `variants.vcf`, `barcodes.tsv` and popscle's merged `pileup.{var,cel,plp}.gz`. A later table from the same pass is one more output of the rule, so on a finished tree the rule runs again once per capture, reads every matrix again and rewrites the tables it wrote before, and no pileup rule runs.

**Memory.** The job writes both tables from one pass. Its memory follows the entry lines of the engine it is reading, not the panel: about 100 bytes per line, summed over that engine's matrices (for vartrix, `ref.mtx` and `alt.mtx` together). The 8GB in `profiles/workflow/config.yaml` therefore holds about 80 million entry lines of one engine. Above that PBS stops the job for memory, the retries ask for the same 8GB, and the rule fails without writing a table. Raise the rule's `mem` in the profile for such a capture.

#### `matrices.pileup.tsv`

One row per engine file: cellSNP-lite's `AD`, `DP` and `OTH` matrices, vartrix's `ref` and `alt` matrices, and popscle's `pileup.plp.gz` (`plp`). The key is `capture_id`, `pileup_engine`, `matrix`. Each row says whether the file agrees with its own size line, with the engine's site and barcode files, and with its sibling files. A failed check is a count, and nothing stops the run.

| Group | Columns | Compares |
|---|---|---|
| First lines | `banner_raw`, `n_comment_lines` | The file's first line as written, and the lines between it and the size line |
| Size line | `n_rows_header`, `n_cols_header`, `n_entries_header`, `n_entries_lines` | The MatrixMarket size line with the entry lines read |
| Axes | `n_rows_axis`, `n_cols_axis`, `n_cols_axis_repeated` | The records of the engine's site file and the barcodes of its barcode file |
| popscle's numbering | `n_rows_axis_misnumbered`, `n_cols_axis_misnumbered` (`plp` row) | The ids of `pileup.var.gz` and `pileup.cel.gz` with their line positions |
| Bad entries | `n_entries_row_out_of_range`, `n_entries_col_out_of_range`, `n_entries_repeated`, `n_entries_non_integer`, `n_entries_negative`, `n_entries_zero` | Each entry with the axes, with the earlier entries and with a count |
| Coverage | `n_rows_with_entry`, `n_rows_with_positive`, `n_cols_with_entry`, `n_cols_with_positive` | Records and barcodes with an entry, and with one above 0 |
| cellSNP-lite | `n_entries_without_dp_entry`, `n_entries_above_dp` (AD row), `n_rows_sum_differs_from_base_info` | AD within DP, and each record's sums with INFO `AD`, `DP` and `OTH` of the base VCF |
| vartrix | `n_lines_unpaired`, `n_zero_lines` (ref and alt rows) | The two files' line lists, and the positions with REF 0 and ALT 0 |

What the engines write, which the checks hold them to:

- cellSNP-lite writes an entry only for a count above 0. DP is REF plus ALT and AD is ALT, so every AD entry has a DP entry at least as large, and OTH holds the other bases. `cellSNP.base.vcf.gz` carries each record's sums over the barcodes as INFO `AD`, `DP` and `OTH`.
- vartrix writes one line list for `ref.mtx` and `alt.mtx`. A barcode with reads scored at a record gets a line in both. The line holds REF 0 and ALT 0, a zero line, when none of those reads gave an allele, or under `--umi`, which the module passes, none of the barcode's UMIs did. A read gives neither allele when it aligns to both with a score below 25, or equally well to both. A UMI gives neither when under 75 per cent of its scored reads agree on one allele.
- souporcell and troublet read `ref.mtx` and `alt.mtx` line by line together. souporcell 2.5 takes the third line of `alt.mtx` as the size line and every later pair of lines as an entry, and troublet stops when the two lines name different positions. troublet counts every line of a record, zero lines included, toward the 20 cells a record needs.
- popscle writes no matrix. The module keeps the merge of its per-chromosome runs. `pileup.plp.gz` holds one line per droplet and SNP with one allele code per UMI, the base of the UMI's first read. Its first two columns number the droplet and the SNP from 0, as positions in `pileup.cel.gz` and `pileup.var.gz`.

How the first lines are read:

- cellSNP-lite writes the banner `%%MatrixMarket matrix coordinate integer general` and vartrix `%%MatrixMarket matrix coordinate real general`, each followed by one comment line. souporcell 2.5 and troublet assume that one line. With another number they stop, or, when only `ref.mtx` differs, souporcell reads each REF count from the wrong line without an error. This table reads the file either way, and `n_comment_lines` shows the number.
- A `symmetric` banner reads as `general`: the entries are taken as written. A `pattern` matrix has no values, so every entry counts in `n_entries_non_integer`.
- The first line of each popscle file is its header, and the line counts start after it, as popscle's reader (demuxlet, freemuxlet) takes them. That reader stops unless the first line is the header `dsc-pileup` writes, `#DROPLET_ID SNP_ID ALLELES BASEQS` for `plp`, which `banner_raw` records. It also stops at a `DROPLET_ID` of `pileup.cel.gz` that differs from its line's position. It numbers SNPs by their line in `pileup.var.gz` and does not read `SNP_ID`. The two `_misnumbered` columns count both kinds of id.
- On the `plp` row the droplet and SNP numbers are checked as 0-based positions against the line counts of `pileup.cel.gz` and `pileup.var.gz`. The size-line, value and comment-line columns are empty there, and the allele codes are not read.

Four kinds of nothing stay apart:

- An engine that did not run for the capture and barcode set has no row. An engine that ran and whose files could not be opened or parsed has rows with `matrix_status` `unreadable` and empty checks, and the rule's log names the fault. A file read beside a sibling that could not be (AD without DP, or one of `ref.mtx` and `alt.mtx` without the other) has `matrix_status` `read_sibling_unreadable`, and its checks against that sibling are empty. Running out of memory is not recorded: it stops the job.
- A record of the site file with no entry in a matrix (`n_rows_axis` minus `n_rows_with_entry`) is a record the engine stored with no count there: in DP, a record whose molecules all carry another base.
- A record the engine did not store is not in its site file and is not counted here. The panel holds every record.
- A vartrix zero line is a stored entry with no allele. `n_zero_lines` counts it apart from a 0 on one allele's line, which `n_entries_zero` counts, and from an absent entry. Where the two files are out of step, or a value is bad, `n_zero_lines` also counts a position with a line in one file only, or whose value was set to 0.

A record that an engine's site file holds twice is two rows of its matrices, and each copy counts in `n_rows_axis` and `n_rows_with_entry`. The panel can write a record twice, and the covered-variant scan writes a record of several bases once for each covered stretch it overlaps. A map from each engine row to its panel record (the row map) tells the copies apart, and this table does not hold one.

What it cannot see: a count that is wrong but agrees with the file's size line, its axes, its sibling files and the base VCF. The checks show that the files are consistent, not that the counts are right. A record or barcode that the engine dropped before writing its files leaves no trace here.

#### `cells.pileup.tsv.gz`

One row per barcode of each matrix engine's barcode file: `cellSNP.samples.tsv` for cellSNP-lite and souporcell's `barcodes.tsv` for vartrix. These are the barcodes each engine was given, the capture's barcode list in the cells set and the selected empty droplets in the empties set (cellSNP-lite only), so a barcode outside them has no row. The key is `capture_id`, `pileup_engine`, `barcode`, and `cellsnp_col` or `vartrix_col` gives the barcode's column in the engine's matrices, since cellSNP-lite sorts the barcodes and vartrix keeps the input order. Each row says how much allele evidence the engine stored for the barcode: the sites it has an entry at, and its molecules by allele summed over those sites.

| Column | cellsnp rows | souporcell rows |
|---|---|---|
| `n_sites_entry` | Sites with a DP, AD or OTH entry | Sites with a line in `ref.mtx` or `alt.mtx` |
| `n_sites_ref`, `n_sites_alt` | DP minus AD above 0; AD above 0 | `ref.mtx` above 0; `alt.mtx` above 0 |
| `n_sites_both`, `n_sites_either` | Both; either | Both; either |
| `n_sites_other_only` | OTH above 0 with no REF or ALT | Empty |
| `n_umi_ref`, `n_umi_alt` | DP minus AD; AD | `ref.mtx`; `alt.mtx` |
| `n_umi_other` | OTH | Empty |
| `n_zero_lines` | Empty | Lines with REF 0 and ALT 0 |

- On cellsnp rows, `n_sites_entry` is `n_sites_either` plus `n_sites_other_only`. On souporcell rows it is `n_sites_either` plus `n_zero_lines`.
- On cellsnp rows, `n_sites_either` is the number of sites with a DP entry. vireo reports the same count as the cell's `n_vars` when its donor file holds every record the pileup stored.
- A molecule is what the engine counts at one site, and the two engines count differently. cellSNP-lite counts one per barcode and UMI, by default the raw UMI (`UR`; a `--UMItag` in `platform_args` overrides it), and the UMI's first read gives its base. vartrix counts one per `UB` whose scored reads agree on one allele at 75 per cent or more. Summed over sites, a molecule that covers two records at one position, or several sites, counts at each.
- A record that an engine's site file holds twice is two sites here, and each copy counts in the `n_sites_` and `n_umi_` columns. The row map tells the copies apart, as for `matrices.pileup.tsv`.

Four kinds of nothing stay apart:

- A barcode of the barcode file with no entry is a row of zeros. A barcode outside the file has no row.
- A site the engine stored where the barcode has no entry counts in none of the `n_sites_` columns. A site the engine did not store is not in its site file.
- A vartrix zero line counts in `n_sites_entry` and `n_zero_lines` and in no allele column.
- An engine that did not run has no rows, and neither has one whose site or barcode file could not be read; `matrices.pileup.tsv` records the second as `unreadable`. One whose site and barcode files were read and a matrix was not has rows with `counts_status` `unreadable` and empty counts. popscle has no rows, since its allele codes are not read; `matrices.pileup.tsv` records that it ran.

What it cannot see: whether the sites tell the pool's donors apart, which needs the panel's genotypes and the demux calls, and which donor or the soup a molecule came from.

### Adding a table

Each per-capture table is declared once, beside the rule that writes it in `workflow/rules/qc.smk`:

```python
qc_table("panel_records.pileup.tsv.gz", "panel_records")
```

`qc_table(name, domain, barcode_sets=None, when=None)` takes the file name, the table's domain, the barcode sets it is written for (`None`: one table per capture; `("cells", "empties")`: one per set, the empties one in `empties/`) and `when`, a function of `(capture_id, platform)` that is true for the captures that get the table (`None`: every capture). `pileup_targets()` then requests the table for those captures under `qc: true`, and `qc_run_record` lists it in `run.json`. A QC file that is not a table, such as a JSON record, is declared with `qc_file(name, barcode_sets=None, when=None)` and listed with its digest. The scan-depth files, for example, exist only where `qc_scan_depth` is on and the souporcell engine runs:

```python
qc_table("panel_records.pileup.scan.tsv.gz", "panel_records_with_depth", when=_scan_depth_here)
qc_file("panel_records.pileup.scan.json", when=_scan_depth_here)
```

The domain is the set of rows a table covers. A table of each set's barcodes gives one word per set, `{"cells": "predemux_cells", "empties": "empties"}`:

| Domain | Rows |
|---|---|
| `panel_records` | every record of the VCF the capture piles at |
| `panel_records_with_depth` | the panel records with a depth position samtools reported, a subset of `panel_records` |
| `panel_samples` | every sample column of that VCF |
| `engine_matrices` | every matrix of each engine that ran in the barcode set, popscle's `pileup.plp.gz` included |
| `predemux_cells` | the barcodes of the capture's list (captures.csv `barcodes`), the `cells` set, as each engine's barcode file holds them |
| `empties` | the barcodes of the empty-droplet selection, the `empties` set, as cellsnp-lite's barcode file holds them |
| `engine_rows` | every row of each engine's site file in the barcode set |
| `raw_matrix_from_lower_bound` | the barcodes of the raw matrix with at least the empties window's lower bound of gene-expression UMIs, and the barcodes of the capture's list that the raw matrix holds |
| `raw_matrix_umi_bins` | UMI bins from 0 to the bin of the capture's largest total, which together count every barcode of the raw matrix |

### The row map: `rows.pileup.tsv.gz`

Each engine writes its own ordered subset of the panel, and a row number of one engine's file means nothing in another's. The row map says, for every row of each engine's site file, which panel record it is, how many it could be and how sure that is. Rules `qc_row_map` and `qc_row_map_empties` write it per capture and barcode set (the empties one in `empties/`). They read the engines' kept site files and the panel table, and for the souporcell engine the site VCF as well.

| Column | Holds |
|---|---|
| `capture_id`, `pileup_engine` | The key's first two parts |
| `cellsnp_row`, `vartrix_row`, `popscle_snp_id` | The row in its own file, one filled per row: the 1-based row of `cellSNP.base.vcf.gz` (the row of cellsnp-lite's matrices), of `variants.vcf` (the row of vartrix's matrices), or popscle's `SNP_ID` in `pileup.var.gz` as written, numbered from 0 |
| `chrom`, `pos`, `ref`, `alt` | As the engine's file writes them, REF and ALT in upper case |
| `panel_record_idx` | The panel record, filled for `unique` and `repeated_emission` rows only |
| `n_candidate_parents` | The panel records equal to the row on what its file carries |
| `mapping_status` | Below |
| `panel_records_sha256` | The digest of the panel the rows were walked against, on every row |

**What a row is matched on.** cellsnp-lite's and popscle's files hold sites only, so a row's candidates are the panel records with its CHROM, POS, REF and ALT (upper case). The souporcell engine's `variants.vcf` holds the panel's own record lines with every sample column, as the covered-variant scan copies them, so a row's candidates are the panel records whose whole line equals the row's. Two records of one allele with different carriers are told apart there, and a sites-only file cannot tell them apart.

**The walk.** The rows are read in file order, and for each contig the walk keeps the furthest panel record it has reached. It moves to a row's candidate only forward on that row's contig. A file may list its contigs in another order than the panel's: popscle's merged `pileup.var.gz` lists chr1 to chr22 in number order (`merge_var.py`), whatever the panel's order. The run record says, per engine, whether a file's contig order matches the order of the panel's records (`contig_order_matches_panel`, against `products.panel.record_contig_order`).

| `mapping_status` | Rule |
|---|---|
| `not_in_panel` | No candidate |
| `unique` | One candidate, past the furthest record reached on its contig; the walk moves to it |
| `one_of_identical_alleles` | Two or more candidates, one of them past the furthest record reached (the walk moves to the first such); or the row repeats the row above it, itself `one_of_identical_alleles` |
| `repeated_emission` | One candidate, the row repeats the row above it, and that row is `unique` or `repeated_emission`; the walk does not move |
| `out_of_order` | Candidates, none past the furthest record reached, and not a repeat as above |

A row repeats the row above it when the two are equal on what the file carries. The covered-variant scan writes a record once for each run of in-range depth among its tested positions, so a deletion can appear on two consecutive rows of `variants.vcf`: the first is `unique` and the second `repeated_emission`, with the same `panel_record_idx`.

After a forward jump, `out_of_order` falls on the row that is in panel order, not on the row that jumped: rows for records 6, 11 and 7, in that order, read `unique`, `unique` and `out_of_order`.

**A worked example.** A panel of five records, and five rows of a sites-only file:

| Panel record | Site |
|---|---|
| 1 | chr1:100 A>G |
| 2 | chr1:200 C>T (copy 1) |
| 3 | chr1:200 C>T (copy 2, other carriers) |
| 4 | chr1:300 G>A |
| 5 | chr1:400 T>C |

| Row | Site | Candidates | Furthest record before | Status | `panel_record_idx` |
|---|---|---|---|---|---|
| 1 | chr1:200 C>T | 2, 3 | none | `one_of_identical_alleles` | |
| 2 | chr1:400 T>C | 5 | 2 | `unique` | 5 |
| 3 | chr1:400 T>C | 5 | 5 | `repeated_emission` | 5 |
| 4 | chr1:300 G>A | 4 | 5 | `out_of_order` | |
| 5 | chr1:500 A>C | none | 5 | `not_in_panel` | |

A sum by panel record over `unique` rows counts record 5 once, while every row is still listed. Rows 1, 3, 4 and 5 are counted beside the result.

**For a later table.** A table keyed by an engine's own file row takes `panel_record_idx` and `mapping_status` from the row map. A sum by panel record, and a join of two engines on `panel_record_idx`, take only rows whose status is `unique` in each engine, and count every other row beside the result. A `repeated_emission` row carries `panel_record_idx` too, so a table that keeps the rows with a filled index, rather than the `unique` rows, counts a record written twice twice. `n_candidate_parents` says how many records a `one_of_identical_alleles` row could be.

The run record gives each engine's rows by status under `products.barcode_sets.<set>.engines.<engine>.row_map`, with `n_rows_resolved_unique` (the rows a sum by panel record may take, one per record), whether the file lists its contigs in the panel's order and whether the map's rows equal the engine's row axis.

The walk is vectorised: candidates come from a sort of the keys, the furthest record reached is a running maximum per contig, and the picks of rows with several candidates come from a pass repeated until it settles, with a loop over those rows alone if it does not.

### The empties set: `droplets.pileup.empties.tsv.gz`, `umi_bins.pileup.empties.tsv`

`select_empty_barcodes` picks a capture's empty droplets for the soup pileup: the barcodes of the raw matrix outside the capture's barcode list whose gene-expression UMI total lies in its window, both ends included. It keeps the selected list and a one-row `summary.csv` that records the window it used, and discards every barcode's total. Rule `qc_empties_selection` reads the same raw matrix and list and that `summary.csv`, counts each barcode's UMIs again as the selector does, and writes two tables in the capture's `empties/` QC folder. The run record reads them and writes the selection's facts and checks under `products.barcode_sets.empties.selection` (below). Both run for every capture under `qc: true` when `barcode_sets` holds `empties`. Nothing is written beside the selector, so neither the selector nor the empties pileup runs again.

| File | Key | One row per | Holds |
|---|---|---|---|
| `droplets.pileup.empties.tsv.gz` | `capture_id`, `barcode` | barcode of the raw matrix with at least the window's lower bound of UMIs, and barcode of the list that the raw matrix holds | `n_umi_gex`, `in_barcode_list`, `in_window`, `is_selected` |
| `umi_bins.pileup.empties.tsv` | `capture_id`, `umi_bin_lo` | UMI bin, from 0 to the bin of the capture's largest total | `umi_bin_hi`, `bin_in_window`, and the barcodes and UMIs outside and inside the list |

**The window.** The tables use the window the selector recorded in its `summary.csv`, so they describe the selection that was made. The config's window is in the run record's collector (`collector.config.parameters.empties.umi_window`), and `config_umi_window_status` says whether the two are the `same` or the config `differs`, as it does when the config changed and the selector did not run again.

**What is counted.** A barcode's total is the sum of its raw-matrix UMIs over the features whose type, the third column of the features file, is `Gene Expression`, as in the selector. A matrix of several modalities adds its gene-expression rows only: antibody, CRISPR guide and multiplexing capture rows are left out, and the run record lists every feature type with its number of features. A features file without a type column counts every row.

**`in_barcode_list`.** The list is the captures sheet's `barcodes` column, the barcodes the module piles as cells. It can be narrower than Cell Ranger's called cells, since a filter upstream (such as a predemux filter) may drop some. A barcode outside the list may therefore still be one of Cell Ranger's cells, and the selector takes it as an empty droplet when its total lies in the window. The table holds no Cell Ranger call, so it cannot tell such a barcode apart.

**Rows.** A barcode of the raw matrix with no row has fewer UMIs than the window's lower bound and is outside the list. It is not absent from the capture: `umi_bins.pileup.empties.tsv` counts it. A barcode of the list that the raw matrix does not hold has no row either, and the run record counts it (`n_not_in_raw_matrix`).

**UMI bins.** Bins start at 0 and at 1, 2 and 5 times each power of ten. The window's lower bound and one past its upper bound are added as starts, so each bin lies wholly inside or outside the window. The bins' barcodes add up to every barcode of the raw matrix.

## The run record: `run.json`

Each capture gets `<outs.qc>/<platform>/<capture_id>/run.json`, written by rule `qc_run_record` with `qc_io.write_json`. It says what this QC run is and what it read. Its two parts are kept apart:

- **The collector** is this QC run: the module's commit, the consumer's commit and the config as resolved now. It says nothing about the run that made the engine outputs.
- **The products** are what is on disk, read now: the site VCF's digests, the contig order of its header and of its records, the BAM's header, and each barcode set's list and engine outputs, with the producer's facts where a kept file gives them.

A collector is not the producer. It can digest what is on disk, but it can state an engine's version, its options and the BAM it read only where a kept file of the run that made the outputs gives them, and writes `unavailable_in_source_run` otherwise. The collector's config can differ from the producer's: a config change that plans no engine job, or a run under `--rerun-triggers mtime`, leaves outputs made under other settings.

The record holds no time stamp and no path that the config does not give as written, so two runs over the same files write the same bytes. Rule `qc_bam_header` writes the BAM's header to a temporary file beside it, which only the run record reads.

| Key | Holds |
|---|---|
| `module`, `units_version`, `capture_id`, `platform` | `sc_pileup`, `1`, the capture |
| `run_id` | 16 hex characters, below |
| `collector.git_commit` | The module's commit at HEAD, read at run time from its own checkout; `unavailable` when the module is not the top of a git checkout or git cannot read it (a checkout another user owns, for one) |
| `collector.git_dirty` | `true` when a tracked file differs from that commit (untracked files do not count); `unavailable: ` and the reason as above |
| `collector.consumer_commit` | Config `consumer_commit` as given, else `not_supplied`. Read at run time, so a new value plans no job |
| `collector.config` | The config resolved for the capture: `engines`, `barcode_sets`, `panel_kind`, `somatic_non_snv`, `panel`, `inputs` (`bam`, `barcodes`, `sites_vcf` and `sites_vcf_piled`, as configured), `parameters` per engine (with the BAM the config routes each engine to) and `containers`, the images as configured |
| `products.panel` | `panel_records_source` (`rebuilt`: the record list was made here from the VCF), `n_records`, `n_samples`, the three digests and `bcftools_version` copied from `panel.pileup.json`, `n_records_cellsnp_loadable`, `n_vcf_header_contigs` and `vcf_header_contig_list_sha256` (the IDs of the header's `##contig` lines in order), `record_contig_order` (contigs in the order the records first name them) and `contigs_in_one_block_each` |
| `products.bam` | `header_sha256`, `n_header_lines`, `n_contigs`, `contig_list_sha256` (the `@SQ` names in order), `n_vcf_header_contigs_in_bam`, `vcf_header_contig_order_matches_bam`, `record_contigs_not_in_bam`, `record_contig_order_matches_bam`, `object_id` |
| `products.barcode_sets.<set>.barcode_list` | `source` (`captures_csv` or `select_empty_barcodes`), `n_barcodes`, `barcode_axis_sha256`, `barcode_members_sha256`, `n_repeated` |
| `products.barcode_sets.<set>.engines.<engine>.files.<file>` | `sha256` and `n_lines` of each kept file the engine wrote |
| `...engines.<engine>.row_axis` | `file`, `n_rows`, `n_header_lines` of the engine's site file |
| `...engines.<engine>.barcode_axis` | `file`, `n_barcodes`, the two barcode digests, `order_against_list` (`same`, `sorted` or `other`), `members_equal_list`, `n_not_in_list`, `n_list_not_in_axis`, `n_repeated` |
| `...engines.<engine>.matrices.<file>` | `n_rows`, `n_cols` and `n_entries` from the size line, and whether they equal the row axis, the barcode axis and the file's entry lines |
| `...engines.<engine>.producer` | `n_logs_expected`, `n_logs_read`, `log_sha256` (by the log's file name), `version`, `options`, `bam` and `from_logs`: each a value from a kept log or `unavailable_in_source_run` |
| `...engines.<engine>.row_map` | The row map's rows of the engine: `n_rows`, `n_rows_by_status`, `n_rows_resolved_unique`, `contig_order_matches_panel`, `n_rows_equal_row_axis` |
| `products.barcode_sets.empties.selection` | How the empties set was chosen, read from the two tables above, the selector's `summary.csv`, the raw matrix and the capture's list: `umi_window` (the selector's) and `config_umi_window_status`, `feature_types_counted`, `raw_matrix` (barcodes, features, features counted, each feature type with its count, the entries of the size line, whether the size line equals the axes, and the digests of the barcodes and features files), `barcode_list` (the capture's list: rows, barcodes, those the raw matrix holds and does not), `counts` (barcodes and UMIs below, in and above the window, outside and inside the list), `share_umi_in_window` and `checks` |
| `tables.<path>` | Each declared table: `n_rows`, `sha256`, `domain` |
| `qc_files.<path>` | Each declared QC file that is not a table: `sha256` |

**The barcode axes.** `barcode_axis_sha256` is the sha256 of the list in its order, one barcode a line, as `zcat barcodes.tsv.gz | sha256sum` gives it; for popscle it is the `BARCODE` column of `pileup.cel.gz` written that way. `barcode_members_sha256` is the same over the sorted distinct barcodes, so a list reordered with the same members changes the first digest and not the second. `order_against_list` is `same` when the axis holds its barcodes in the list's order (as a subsequence when the members differ), else `sorted` when it is in byte order, else `other`.

**The empties selection.** `share_umi_in_window` gives the UMIs of the barcodes outside the list that lie in the window over two denominators: the UMIs of every barcode outside the list with at least the lower bound (`of_outside_list_from_lower_bound`), and the UMIs of every barcode outside the list (`of_outside_list`). Each says how much of the RNA outside the list the soup pileup reads. Neither is the share of a cell's RNA that is ambient, and neither says that the selected droplets are empty: a barcode in the window may hold debris of a cell or a copy of another capture's cell, and a barcode above the window may be a cell that the list leaves out. Its two checks are recorded values:

- `selector_list` compares the barcodes `is_selected` marks with the selector's `barcodes.tsv.gz`, by members. `differ` comes with the count each holds alone, and means that the list or the raw matrix changed after the selector ran.
- `selector_summary` compares the fields of `summary.csv` computed again from the tables and the list: the raw matrix's barcodes, the list's barcodes and those of them in the window, and the selected barcodes and their UMIs.

The empties pileup's barcode file against the selected list is the empties set's `engines.cellsnp.barcode_axis` (`members_equal_list`, `order_against_list`), and the selected list's digest is its `barcode_list.barcode_axis_sha256`. The selector writes its list sorted in byte order, and cellsnp-lite 1.2.2 sorts the barcodes it is given before it writes them, so the order is `same`.

**What the kept logs give.** The engines' rules write their logs under `outs.logs`. The run record reads a log by its path when it exists; logs are not inputs, so a tree without them, such as a copy a consumer tracks with DVC, plans nothing for them. Every log read is counted and digested, and a fact comes only from a log in the tool's own form: a cellsnp-lite log that does not open with its start line gives none.

| Engine | Log | Gives | Does not give |
|---|---|---|---|
| cellsnp | `cellsnp/<platform>/<capture_id>.log` | `n_candidate_variants` (records loaded from the site VCF), `n_barcodes`, `max_depth_unlimited`, `finished` | version, options, BAM: cellsnp-lite 1.2.2 logs none |
| souporcell | `souporcell/<platform>/<capture_id>/covered_variants.log` | `scan_samtools_version`, from the first line of `samtools --version` the scan writes | the BAM |
| souporcell | `souporcell/<platform>/<capture_id>/vartrix.log` | nothing: at its default `--log-level error` vartrix logs no version and no option | version, options, BAM |
| popscle | `popscle/<platform>/<capture_id>/dsc_pileup_<chrom>.log`, one per chromosome | `options` in effect (without the three that name a per-chromosome temporary file), `options_agree_across_logs`, `n_markers_read` (summed) | version; the BAM, since dsc-pileup reads a temporary per-chromosome cut of it |

The empties set has its own cellsnp log, `empties/cellsnp/<platform>/<capture_id>.log`.

**What a digest covers.**

- A file's `sha256` is of its content, decompressed for `.gz`. Equal digests mean equal content; they say nothing about how the file was made.
- The three panel digests are copied from `panel.pileup.json` (bcftools' own text, under the bcftools version it records), never computed again with another serialization.
- `header_sha256` is of `samtools view -H --no-PG`. It names a header and not the reads: two BAMs with one header and different reads share it. `object_id` holds captures.csv's optional `bam_object_id` as given, an id of the BAM's content that the consumer trusts (such as its DVC md5), and `not_supplied` without one.
- `log_sha256` is of each log's text, keyed by the log's file name. A log holds the times of its run, so its digest changes with every run, even over identical outputs.
- Two contig orders are checked against the BAM's `@SQ` lines. `vcf_header_contig_order_matches_bam` is popscle's own check (dsc-pileup stops before it reads a record when it fails): walking the `@SQ` lines in order, the header's position of each contig its `##contig` lines list rises, and at least one is listed. `record_contig_order_matches_bam` is about the records: every contig the records name is in the BAM's header, the records of each contig form one block, and the blocks come in the `@SQ` order. A VCF can pass one and fail the other.
- `run_id` is the first 16 hex characters of a sha256 over what is known before any output is written: the module, the units version, the capture, the collector's config, the panel's digests, bcftools version and header contig list, each barcode list's ordered digest and the BAM's header digest and object id. It leaves out the commit keys, the configured paths (`inputs` and `panel.common_sites`, which stay in the record: each file they name is named by its digest, and a path differs between clones), the engine outputs and the QC files, so equal `run_id` values do not prove equal products: compare `git_commit` and the digests under `products`, `tables` and `qc_files` too.

**In comparisons.** `.tests/integration/compare_golden.py` reads a `.json` file as JSON and leaves out `git_commit`, `git_dirty`, `consumer_commit` and `log_sha256` at every level. Every other value is compared.
## Writing and reading from a script

QC rules run `script:` files in the controller's environment (standard library, pandas and numpy). Snakemake 7.32 adds the folder of a local script to `sys.path`, so a script in `workflow/scripts/` imports the shared module by name:

```python
import qc_io

qc_io.write_table(df, snakemake.output.cells)   # the table is named by its file
cells = qc_io.read_table(path)                  # ids stay text, ints become Int64
```

Snakemake runs a copy of the script from `.snakemake/scripts/`, so a script finds repository files through `qc_io` (`qc_io.DICTIONARY`), not through its own `__file__`.

`qc_io.write_json(path, record)` writes a JSON record whose bytes depend on its content only: keys sorted at every level, two spaces of indent, `\n` line ends and no time stamp. `qc_io.atomic_write_bytes(path, data)` writes any other file through a temporary file and a rename, as `write_table` and `write_json` do.

`qc_io.iter_mtx(path)` streams a MatrixMarket file in chunks of integer triplets, and `qc_io.read_mtx_header(path)` reads its size line. Neither checks the entries against the size line or the matrix's axes; the script that reads a matrix does.

`qc_io.sha256_and_lines(path)` gives a file's digest and its line count from one read. `qc_io.read_barcode_list(path)` reads a one-barcode-per-line file (the capture's list, cellsnp-lite's `cellSNP.samples.tsv`, the souporcell engine's `barcodes.tsv`) and `qc_io.read_popscle_barcodes(path)` the `BARCODE` column of popscle's `pileup.cel.gz`, each in file order.

The engines' row axes, in file order: `qc_io.read_vcf_sites(path)` gives CHROM, POS, REF and ALT (upper case) of a VCF (`cellSNP.base.vcf.gz`, `variants.vcf`, a panel), `qc_io.read_popscle_var(path)` the same with `popscle_snp_id` from `pileup.var.gz`, and `qc_io.vcf_line_hashes(path)` a 64-bit hash of each record line as written. `qc_io.count_leading_lines(path)` counts a file's header lines.

`write_table` sorts and formats the frame by the dictionary and refuses, naming the column and the first bad value, every table the check below would fail. A table is named by its file, as the check names it. The writer also refuses a float of 2^53 or more in an `int` column, since such a float may not be the integer it stood for. It judges a share by the value it will write: a share outside 0 to 1 by a rounding residue (up to 1e-12) is written as 0 or 1, so the residue does not stop a rule. It converts each column once and lets pandas write the sorted rows in chunks, so its memory stays near that of the frame. `read_table` casts each column from the dictionary and checks nothing else.

The rules themselves live in `workflow/scripts/qc_schema.py`, which the writer and the check both import. It uses the standard library only, so the check runs without pandas.

## Checks

- `.tests/unit/check_qc_tables.py` reads the dictionary and checks every table under the paths it is given: the columns against the dictionary, the key columns first, no empty or repeated key, the row order, sorted pairs, no `NA`-like word outside a `_raw` column, the types (an `int` within int64), a category's listed words, the range of a share and no NUL character. It checks the dictionary as well, a category's list of words among it, and fails when the dictionary lists tables and none is found. It reads one row at a time and compares each key with the row above.
- `./run_test.sh --check` runs it over `outs.qc` of the fixture config (by default `<outs.root>/qc`) after the golden comparison.
- The unit tests run the writer and the check on the same faulty tables, so a rule added to one and not the other fails a test.
- A new QC rule is added to `QC_ALLOWED_RULES` in `.tests/unit/test_workflow.py`, so the test that keeps the pileup rules from running again on a finished capture lets it run (see the README, Testing). A QC rule that is costly to run again, such as one that reads the BAM, is also added to `QC_COSTLY_RULES`, which keeps the digests of its text, its files and its jobs.
