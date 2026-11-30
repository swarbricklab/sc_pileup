"""The rules of sc_pileup's QC tables, in one place for the writer and the check.

docs/qc_tables.md states the rules. This module reads the column dictionary,
workflow/schemas/qc_columns.tsv, checks it, and says what a written value must
look like: its type, a category's listed words, the words that mean a missing
value, the range of a share, the order of a key part and the order of a
symmetric pair. qc_io.write_table refuses a table that breaks one of them, and
.tests/unit/check_qc_tables.py fails on it. It uses the standard library only,
so the check runs without pandas. It reads and writes no table.
"""

import re
from pathlib import Path

DICTIONARY = Path(__file__).resolve().parent.parent / "schemas" / "qc_columns.tsv"
# The dictionary's header: nine columns every repository has, then two optional.
REQUIRED_COLUMNS = ["table", "column", "key_position", "type", "unit", "numerator",
                    "denominator", "blind_to", "written_by"]
OPTIONAL_COLUMNS = ["definition", "values"]
TYPES = ("id", "int", "float", "bool", "category")
# Words that read as a missing value. A missing value is written empty; only a
# column whose name ends in `_raw` (a tool's own word, unchanged) may hold one.
# The list holds pandas' default missing-value words (STR_NA_VALUES in
# pandas/_libs/parsers.pyx, the same in pandas 2.1 to 3.1), written out here so
# this module needs no pandas, and three more.
NA_WORDS = frozenset(["#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan",
                      "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None",
                      "n/a", "nan", "null", "NAN", "NaT"])
FLOAT_FORMAT = "%.6g"  # six significant figures: stable across platforms
SHARE_RANGE = (0.0, 1.0)  # a share_ column holds a proportion, never a percentage
# A share outside the range by no more than this is a rounding residue (such as
# 1 - a/b - c/b), and the writer writes the end of the range for it.
SHARE_RESIDUE = 1e-12
INT64_RANGE = (-2 ** 63, 2 ** 63 - 1)  # what an int column may hold (pandas' Int64)
TABLE_NAME = re.compile(r"^[a-z][a-z0-9_]*(\.[a-z][a-z0-9_]*)+$")
POSITION = re.compile(r"^[1-9][0-9]*$")
INT = re.compile(r"^-?(0|[1-9][0-9]*)$")
FLOAT = re.compile(r"^-?(([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?|inf)$")


def is_file_row(column):
    """A row number named for its file (cellsnp_row, vartrix_row,
    popscle_snp_id): the only key parts that may share a key position."""
    return column.endswith("_row") or column == "popscle_snp_id"


def int_by_name(column, is_key):
    """True when the column's name makes it an integer: an `n_` count, and a key
    part that is a record index, a file row or a position."""
    return column.startswith("n_") or (is_key and (
        column.endswith("_idx") or is_file_row(column) or column == "pos"))


class TableSpec:
    """One table of the dictionary.

    columns:  every column, in dictionary order.
    types:    column -> one of TYPES.
    values:   column -> the listed words of a category (empty for another type).
    key:      the key positions in order, each a list of columns. A position
              holds one column, or several file rows of which exactly one is
              filled on each row.
    pairs:    the symmetric pairs, (<name>_1, <name>_2), both key columns.
    """

    def __init__(self, name):
        self.name = name
        self.columns = []
        self.types = {}
        self.values = {}
        self.positions = {}

    @property
    def key(self):
        return [self.positions[p] for p in sorted(self.positions)]

    @property
    def key_columns(self):
        return [c for pos in self.key for c in pos]

    @property
    def ordered_columns(self):
        """Key columns first, by position; then the rest in dictionary order."""
        keys = self.key_columns
        return keys + [c for c in self.columns if c not in keys]

    @property
    def pairs(self):
        keys = self.key_columns
        return [(c, c[:-2] + "_2") for c in keys if c.endswith("_1") and c[:-2] + "_2" in keys]

    def is_share(self, column):
        return column.startswith("share_")

    def checks_na_words(self, column):
        return not column.endswith("_raw")


def parse_dictionary(text):
    """({table: TableSpec}, [problems]) from the dictionary's text. A problem
    is a sentence naming the line or the table; no problem means the dictionary
    follows the rules."""
    problems = []
    lines = text.split("\n")
    header = lines[0].split("\t")
    n_opt = len(header) - len(REQUIRED_COLUMNS)
    if (header[:len(REQUIRED_COLUMNS)] != REQUIRED_COLUMNS
            or header[len(REQUIRED_COLUMNS):] != OPTIONAL_COLUMNS[:max(n_opt, 0)]):
        return {}, ["header must be " + " ".join(REQUIRED_COLUMNS) + ", then optionally "
                    + " ".join(OPTIONAL_COLUMNS) + "; got " + " ".join(header)]
    tables, seen = {}, set()
    for n, ln in enumerate(lines[1:], start=2):
        if not ln:
            continue
        f = ln.split("\t")
        if len(f) != len(header):
            problems.append(f"line {n}: {len(f)} fields, the header has {len(header)}")
            continue
        r = dict(zip(header, f))
        t, c, kind, kp = r["table"], r["column"], r["type"], r["key_position"]
        if not TABLE_NAME.match(t):
            problems.append(f"line {n}: table name '{t}' is not <unit>.<module>[.<topic>]")
        if not c:
            problems.append(f"line {n}: empty column name")
        if (t, c) in seen:
            problems.append(f"line {n}: {t} {c} is listed twice")
        seen.add((t, c))
        if kind not in TYPES:
            problems.append(f"line {n}: type '{kind}' is not one of " + ", ".join(TYPES))
        if kp and not POSITION.match(kp):
            problems.append(f"line {n}: key_position '{kp}' is not a positive integer")
            kp = ""
        values = [v for v in r.get("values", "").split("|") if v]
        if values and kind != "category":
            problems.append(f"line {n}: values are listed for a {kind} column")
        if kind == "category" and not values:
            problems.append(f"line {n}: {c} is category and lists no values; a column "
                            "with an open vocabulary is id")
        problems += [f"line {n}: {p}" for p in _name_problems(c, kind, bool(kp))]
        s = tables.setdefault(t, TableSpec(t))
        s.columns.append(c)
        s.types[c] = kind
        s.values[c] = frozenset(values)
        if kp:
            s.positions.setdefault(int(kp), []).append(c)
    for t, s in tables.items():
        if not s.positions:
            problems.append(f"table {t}: no key column")
            continue
        if sorted(s.positions) != list(range(1, len(s.positions) + 1)):
            problems.append(f"table {t}: key positions {sorted(s.positions)} are not "
                            f"1 to {len(s.positions)}")
        for p, cols in sorted(s.positions.items()):
            if len(cols) > 1 and not all(is_file_row(c) for c in cols):
                problems.append(f"table {t}: key position {p} is shared by "
                                + ", ".join(cols) + "; only file rows (*_row, "
                                "popscle_snp_id) share a position")
            if len({s.types[c] for c in cols}) > 1:
                problems.append(f"table {t}: the columns of key position {p} differ in type")
        if "capture_id" in s.columns and s.positions.get(1) != ["capture_id"]:
            problems.append(f"table {t}: capture_id must be key position 1")
    return tables, problems


def _name_problems(column, kind, is_key):
    """The name-and-type rules of a dictionary row."""
    out = []
    if int_by_name(column, is_key) and kind != "int":
        out.append(f"{column} is {kind}; " + ("an n_ column" if column.startswith("n_")
                                               else "this key part") + " is int")
    if column.startswith("share_") and kind != "float":
        out.append(f"{column} is {kind}; a share_ column is float")
    if is_key and kind == "float":
        out.append(f"{column} is a float key part; a key part is id, int, bool or category")
    if column.endswith("_raw") and kind != "id":
        out.append(f"{column} is {kind}; a _raw column keeps a tool's own words and is id")
    return out


def read_dictionary(path=None):
    """({table: TableSpec}, [problems]) from the dictionary file (default
    DICTIONARY)."""
    with open(path or DICTIONARY, newline="") as fh:
        return parse_dictionary(fh.read())


def table_name(path):
    """`cells.pileup.tsv.gz` -> `cells.pileup` (the dictionary's table name)."""
    name = Path(path).name
    for suffix in (".gz", ".tsv"):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
    return name


def word_problem(spec, column, word):
    """Why a written word breaks its column's rules, or None. "" (a missing
    value) passes here; whether a key part may be empty is the key's rule."""
    if word == "":
        return None
    if "\x00" in word:
        return "NUL character"
    kind = spec.types[column]
    if spec.checks_na_words(column) and word in NA_WORDS:
        return "missing value written as a word"
    if kind == "int":
        if not INT.match(word):
            return "type"
        if not INT64_RANGE[0] <= int(word) <= INT64_RANGE[1]:
            return "integer outside int64"
    if kind == "float":
        if not FLOAT.match(word):
            return "type"
        if spec.is_share(column) and not SHARE_RANGE[0] <= float(word) <= SHARE_RANGE[1]:
            return "share outside 0 to 1"
    if kind == "bool" and word not in ("true", "false"):
        return "type"
    if kind == "category" and word not in spec.values[column]:
        return "category word not listed"
    return None


def sort_value(word, kind):
    """The value a key part sorts by: an int as a number (2 before 10), any other
    type as text in code-point order, which for UTF-8 is byte (C locale) order.
    A word that is not an int sorts after every int."""
    if kind == "int":
        return (0, int(word)) if INT.match(word) else (1, word)
    return word
