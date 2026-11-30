# QC tables

The QC tables describe what each engine read and stored, one table per unit (a panel record, a stored row, a cell). They are written from kept outputs only, so adding one never runs a pileup again. This page gives their layout, their format, the column dictionary, the shared code that writes them and the checks that guard them.

## Where they go

- A capture's tables go in `<outs.root>/qc/<platform>/<capture_id>/`.
- The tables of the `empties` barcode set sit in an `empties/` subfolder with the same file names.
- The metrics CSVs stay where they are, `<outs.root>/qc/<platform>/<capture_id>.metrics.csv` and `<outs.root>/qc/cohort_metrics.csv`.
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

## Writing and reading from a script

QC rules run `script:` files in the controller's environment (standard library, pandas and numpy). Snakemake 7.32 adds the folder of a local script to `sys.path`, so a script in `workflow/scripts/` imports the shared module by name:

```python
import qc_io

qc_io.write_table(df, snakemake.output.cells)   # the table is named by its file
cells = qc_io.read_table(path)                  # ids stay text, ints become Int64
```

Snakemake runs a copy of the script from `.snakemake/scripts/`, so a script finds repository files through `qc_io` (`qc_io.DICTIONARY`), not through its own `__file__`.

`write_table` sorts and formats the frame by the dictionary and refuses, naming the column and the first bad value, every table the check below would fail. A table is named by its file, as the check names it. The writer also refuses a float of 2^53 or more in an `int` column, since such a float may not be the integer it stood for. It judges a share by the value it will write: a share outside 0 to 1 by a rounding residue (up to 1e-12) is written as 0 or 1, so the residue does not stop a rule. It converts each column once and lets pandas write the sorted rows in chunks, so its memory stays near that of the frame. `read_table` casts each column from the dictionary and checks nothing else.

The rules themselves live in `workflow/scripts/qc_schema.py`, which the writer and the check both import. It uses the standard library only, so the check runs without pandas.

## Checks

- `.tests/unit/check_qc_tables.py` reads the dictionary and checks every table under the paths it is given: the columns against the dictionary, the key columns first, no empty or repeated key, the row order, sorted pairs, no `NA`-like word outside a `_raw` column, the types (an `int` within int64), a category's listed words, the range of a share and no NUL character. It checks the dictionary as well, a category's list of words among it, and fails when the dictionary lists tables and none is found. It reads one row at a time and compares each key with the row above.
- `./run_test.sh --check` runs it over `<outs.root>/qc` of the fixture config after the golden comparison.
- The unit tests run the writer and the check on the same faulty tables, so a rule added to one and not the other fails a test.
- A new QC rule is added to `QC_ALLOWED_RULES` in `.tests/unit/test_workflow.py`, so the test that keeps the pileup rules from running again on a finished capture lets it run (see the README, Testing).
