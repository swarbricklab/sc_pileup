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
- The digest of a `.tsv.gz` table is the sha256 of its decompressed content, since gzip's bytes differ between zlib builds.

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

## Writing and reading from a script

QC rules run `script:` files in the controller's environment (standard library, pandas and numpy). Snakemake 7.32 adds the folder of a local script to `sys.path`, so a script in `workflow/scripts/` imports the shared module by name:

```python
import qc_io

qc_io.write_table(df, snakemake.output.cells)   # the table is named by its file
cells = qc_io.read_table(path)                  # ids stay text, ints become Int64
```

Snakemake runs a copy of the script from `.snakemake/scripts/`, so a script finds repository files through `qc_io` (`qc_io.DICTIONARY`), not through its own `__file__`.

`qc_io.write_json(path, record)` writes a JSON record whose bytes depend on its content only: keys sorted at every level, two spaces of indent, `\n` line ends and no time stamp. `qc_io.atomic_write_bytes(path, data)` writes any other file through a temporary file and a rename, as `write_table` and `write_json` do.

`write_table` sorts and formats the frame by the dictionary and refuses, naming the column and the first bad value, every table the check below would fail. A table is named by its file, as the check names it. The writer also refuses a float of 2^53 or more in an `int` column, since such a float may not be the integer it stood for. It judges a share by the value it will write: a share outside 0 to 1 by a rounding residue (up to 1e-12) is written as 0 or 1, so the residue does not stop a rule. It converts each column once and lets pandas write the sorted rows in chunks, so its memory stays near that of the frame. `read_table` casts each column from the dictionary and checks nothing else.

The rules themselves live in `workflow/scripts/qc_schema.py`, which the writer and the check both import. It uses the standard library only, so the check runs without pandas.

## Checks

- `.tests/unit/check_qc_tables.py` reads the dictionary and checks every table under the paths it is given: the columns against the dictionary, the key columns first, no empty or repeated key, the row order, sorted pairs, no `NA`-like word outside a `_raw` column, the types (an `int` within int64), a category's listed words, the range of a share and no NUL character. It checks the dictionary as well, a category's list of words among it, and fails when the dictionary lists tables and none is found. It reads one row at a time and compares each key with the row above.
- `./run_test.sh --check` runs it over `outs.qc` of the fixture config (by default `<outs.root>/qc`) after the golden comparison.
- The unit tests run the writer and the check on the same faulty tables, so a rule added to one and not the other fails a test.
- A new QC rule is added to `QC_ALLOWED_RULES` in `.tests/unit/test_workflow.py`, so the test that keeps the pileup rules from running again on a finished capture lets it run (see the README, Testing). A QC rule that is costly to run again, such as one that reads the BAM, is also added to `QC_COSTLY_RULES`, which keeps the digests of its text, its files and its jobs.
