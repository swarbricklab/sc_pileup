#!/usr/bin/env python3
"""Check QC tables against the column dictionary (standard library only).

Every `.tsv` and `.tsv.gz` file under the given paths is a QC table, named for
its table (`cells.pileup.tsv.gz` is table `cells.pileup`). The rules are in
docs/qc_tables.md and, in code, in workflow/scripts/qc_schema.py, which the
writer (qc_io.write_table) applies as well. For each table this asserts:

  * the table has rows in the dictionary, every column of the file is in the
    dictionary and every dictionary column is in the file;
  * the declared key columns come first, in key order;
  * no key part is empty, and where file rows share a key position exactly
    one of them is filled;
  * the rows are in key order (an int key part as a number, text in byte
    order), and no key is written twice: each row's key is compared with the
    row above, so in a table whose rows are in order every repeated key is
    found, and rows out of order are reported as such;
  * symmetric pairs (key columns `<name>_1` and `<name>_2`) are sorted;
  * no `NA`, `nan` or similar word (pandas' default missing-value words among
    them) outside a column whose name ends in `_raw`;
  * every value fits its column's type (an int within int64), a category's
    listed words and, for a `share_` column, 0 to 1, and no value holds a NUL
    character;
  * every row has the header's number of fields, and lines end in `\\n` only.

It checks the dictionary itself too (its header, key positions, each column's
type against its name, and that a category lists its words), and changes
nothing. It fails when the
dictionary lists tables and none is found under the paths, since a check of
nothing would pass. It does not check that a table holds the rows it should
(every cell, every panel record) or that a value is right; those are the
tests of the rule that writes it. Exit 0 when every table passes, 1 otherwise.

Usage: check_qc_tables.py [--dictionary PATH] PATH [PATH ...]
"""
import gzip
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import qc_schema  # noqa: E402  (standard library only)

DICTIONARY = qc_schema.DICTIONARY
MAX_EXAMPLES = 3


class Problems:
    """Counts per kind of problem, with the first few examples of each."""

    def __init__(self):
        self.counts, self.examples = {}, {}

    def add(self, kind, example):
        self.counts[kind] = self.counts.get(kind, 0) + 1
        if len(self.examples.setdefault(kind, [])) < MAX_EXAMPLES:
            self.examples[kind].append(example)

    def lines(self):
        return [f"{kind} ({n}): " + "; ".join(self.examples[kind])
                for kind, n in self.counts.items()]


def _lines(path):
    """The file's lines with their line ends, decoded as UTF-8 (gzip aware)."""
    raw = gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb")
    return io.TextIOWrapper(raw, encoding="utf-8", newline="")


def check_table(path, spec):
    """([problems as text], row count) for one table; no problems means it passes.
    Holds one row and the key of the row above in memory."""
    p = Problems()
    with _lines(path) as fh:
        try:
            header_line = fh.readline()
        except UnicodeDecodeError:
            return ["the file is not UTF-8 text"], 0
        if not header_line:
            return ["empty file (no header line)"], 0
        if not header_line.endswith("\n") or "\r" in header_line:
            p.add("line ends", "line 1 does not end in \\n alone")
        header = header_line.rstrip("\r\n").split("\t")
        if len(set(header)) != len(header):
            p.add("columns", "a column name appears twice in the header")
        extra = [c for c in header if c not in spec.types]
        missing = [c for c in spec.columns if c not in header]
        if extra:
            p.add("columns", "not in the dictionary: " + ", ".join(extra))
        if missing:
            p.add("columns", "in the dictionary but not in the table: " + ", ".join(missing))
        key_cols = spec.key_columns
        if header[:len(key_cols)] != key_cols:
            p.add("key columns first", "expected " + ", ".join(key_cols)
                  + " first, got " + ", ".join(header[:len(key_cols)]))
        if "columns" in p.counts or "key columns first" in p.counts:
            return p.lines(), sum(1 for _ in fh)  # the row checks need the declared layout
        idx = {c: i for i, c in enumerate(header)}
        key_idx = [[idx[c] for c in pos] for pos in spec.key]
        key_kind = [spec.types[pos[0]] for pos in spec.key]
        pairs = [(idx[c1], idx[c2], spec.types[c1]) for c1, c2 in spec.pairs]
        previous, n_rows = None, 0
        try:
            for n, line in enumerate(fh, start=2):
                n_rows += 1
                if not line.endswith("\n") or "\r" in line:
                    p.add("line ends", f"line {n} does not end in \\n alone")
                f = line.rstrip("\r\n").split("\t")
                if len(f) != len(header):
                    p.add("row shape", f"line {n}: {len(f)} fields, the header has {len(header)}")
                    continue
                key = []
                for kind, cols in zip(key_kind, key_idx):
                    filled = [f[i] for i in cols if f[i] != ""]
                    if not filled:
                        p.add("empty key part", f"line {n}: " + "|".join(header[i] for i in cols))
                        key = None
                        break
                    if len(filled) > 1:
                        p.add("two columns of one key position filled",
                              f"line {n}: " + "|".join(header[i] for i in cols))
                    key.append(qc_schema.sort_value(filled[0], kind))
                if key is not None:
                    key = tuple(key)
                    if key == previous:
                        p.add("key written twice", f"line {n}")
                    elif previous is not None and key < previous:
                        p.add("row order", f"line {n} sorts before the line above it")
                    previous = key
                for i1, i2, kind in pairs:
                    if f[i1] and f[i2] and (qc_schema.sort_value(f[i1], kind)
                                            > qc_schema.sort_value(f[i2], kind)):
                        p.add("pair not sorted",
                              f"line {n}: {header[i1]} '{f[i1]}' after {header[i2]} '{f[i2]}'")
                for col, v in zip(header, f):
                    why = qc_schema.word_problem(spec, col, v)
                    if why:
                        p.add(why, f"line {n}: {col} '{v}' ({spec.types[col]}"
                              + (", " + "|".join(sorted(spec.values[col]))
                                 if spec.values[col] else "") + ")")
        except UnicodeDecodeError:
            p.add("encoding", "the file is not UTF-8 text")
    return p.lines(), n_rows


def find_tables(paths):
    found, missing = [], []
    for raw in paths:
        path = Path(raw)
        if path.is_dir():
            found += sorted(q for q in path.rglob("*") if q.is_file()
                            and (q.name.endswith(".tsv") or q.name.endswith(".tsv.gz")))
        elif path.is_file():
            found.append(path)
        else:
            missing.append(path)
    return found, missing


def check_paths(paths, dictionary=DICTIONARY, out=None):
    """Check every table under `paths` and print a report.
    Returns (n_tables, n_problems): n_problems counts failed tables, a
    dictionary with problems, paths that do not exist, and no table found
    where the dictionary lists some."""
    out = out or sys.stdout
    tables, dict_problems = qc_schema.read_dictionary(dictionary)
    print(f"dictionary {dictionary}: {len(tables)} table(s)", file=out)
    n_problems = 0
    if dict_problems:
        n_problems += 1
        print("FAIL  the dictionary", file=out)
        for line in dict_problems:
            print("      " + line, file=out)
    found, missing = find_tables(paths)
    for path in missing:
        n_problems += 1
        print(f"FAIL  {path}: no such file or folder", file=out)
    if tables and not found:
        n_problems += 1
        print(f"FAIL  the dictionary lists {len(tables)} table(s) and none was found under "
              + ", ".join(str(p) for p in paths), file=out)
    n_passed = 0
    for path in found:
        name = qc_schema.table_name(path)
        if name not in tables:
            n_problems += 1
            print(f"FAIL  {path}: table '{name}' has no rows in the dictionary", file=out)
            continue
        problems, n_rows = check_table(path, tables[name])
        if problems:
            n_problems += 1
            print(f"FAIL  {path} ({name}, {n_rows} rows)", file=out)
            for line in problems:
                print("      " + line, file=out)
        else:
            n_passed += 1
            print(f"OK    {path} ({name}, {n_rows} rows)", file=out)
    print(f"checked {len(found)} table(s), {n_passed} passed: "
          + ("PASS" if not n_problems else "FAIL"), file=out)
    return len(found), n_problems


def main(argv):
    args = list(argv[1:])
    dictionary = DICTIONARY
    if args[:1] == ["--dictionary"] and len(args) > 1:
        dictionary, args = Path(args[1]), args[2:]
    if not args or args[0].startswith("-"):
        print(__doc__)
        return 2
    _, n_problems = check_paths(args, dictionary)
    return 1 if n_problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
