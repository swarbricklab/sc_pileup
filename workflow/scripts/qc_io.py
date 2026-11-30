"""Shared writing and reading for sc_pileup's QC tables.

The table rules are in docs/qc_tables.md, and qc_schema.py holds them in code
for this module and for the table check (.tests/unit/check_qc_tables.py):
tab-separated text, the key columns first, ids as text, an empty string for a
missing value, `true`/`false`, an integer key part sorted as a number, and a
`.tsv.gz` whose bytes do not depend on when it was written. Every table and
column has a row in the column dictionary, workflow/schemas/qc_columns.tsv.

QC scripts run under Snakemake's `script:` directive in the controller's
environment (standard library, pandas and numpy). Snakemake 7.32 appends the
folder of a local script to `sys.path` before it runs the script, so a script
in workflow/scripts/ imports this module by name:

    import qc_io

Snakemake runs a copy of the script from .snakemake/scripts/, so a script finds
repository files through this module (`qc_io.DICTIONARY`), not its own
`__file__`. Outside Snakemake (tests, a shell), put workflow/scripts/ on
`sys.path` first.
"""

import contextlib
import csv
import gzip
import hashlib
import io
import json
import os
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.api import types as ptypes

import qc_schema
from qc_schema import DICTIONARY, FLOAT_FORMAT, table_name

GZIP_LEVEL = 6
CHUNK_ROWS = 100_000  # rows handed to pandas' writer at a time
_BOOL_WORDS = pd.Index(["false", "true", ""], dtype=object)
# A float holds every integer below this exactly, and not every one above it.
_FLOAT_EXACT_INT = 2 ** 53


# --------------------------------------------------------------------------- #
# The column dictionary
# --------------------------------------------------------------------------- #
@lru_cache(maxsize=8)
def _dictionary(path, mtime_ns, size):
    return qc_schema.read_dictionary(path)


def table_spec(table, dictionary=None):
    """The qc_schema.TableSpec of `table` from the dictionary at `dictionary`
    (default DICTIONARY). Raises KeyError for a table it does not list and
    ValueError when the dictionary breaks its own rules, which the table check
    would fail on. A dictionary is read again only when its file changes."""
    path = str(dictionary or DICTIONARY)
    st = os.stat(path)
    tables, problems = _dictionary(path, st.st_mtime_ns, st.st_size)
    if problems:
        raise ValueError("the column dictionary breaks its rules: " + "; ".join(problems))
    if table not in tables:
        raise KeyError("table '" + table + "' has no rows in the column dictionary; "
                       "add them to workflow/schemas/qc_columns.tsv")
    return tables[table]


# --------------------------------------------------------------------------- #
# Writing a table
# --------------------------------------------------------------------------- #
def _refuse(spec, col, what, s, bad):
    """ValueError naming the column, the fault, how many rows and the first."""
    bad = np.asarray(bad, dtype=bool)
    first = s.iloc[int(np.flatnonzero(bad)[0])]
    raise ValueError(f"table {spec.name}: column {col} {what} on {int(bad.sum())} "
                     f"row(s), first {first!r}")


def _not_numbers(s, miss):
    """Rows holding a value that is not a number (a bool counts as not one)."""
    return ~np.asarray(miss, dtype=bool) & np.fromiter(
        (not isinstance(v, (int, float, np.number)) or isinstance(v, (bool, np.bool_))
         for v in s.to_numpy(dtype=object)), dtype=bool, count=len(s))


def _what(s, bad):
    """What the first bad value is: text, booleans, or its type's name."""
    v = s.iloc[int(np.flatnonzero(bad)[0])]
    return "text" if isinstance(v, str) else (
        "booleans" if isinstance(v, (bool, np.bool_)) else type(v).__name__)


def _kind_of(vals):
    """pandas' inferred kind of the non-missing values ('integer', 'string',
    'boolean', 'floating', 'empty', ...), whatever the dtype that holds them
    (object under pandas 2, str under pandas 3, a categorical, an array)."""
    if isinstance(vals.dtype, pd.CategoricalDtype):
        vals = vals.astype(object)
    return ptypes.infer_dtype(vals, skipna=True)


def _int_column(spec, col, s):
    """An integer column (kept as it is when it already is one), else Int64
    with NA for a missing value. Refuses a value outside int64, which a reader
    cannot hold as Int64, and a float that is not a whole number or is 2^53 or
    more, which may not be the integer it stood for."""
    miss = s.isna()
    lo, hi = qc_schema.INT64_RANGE
    outside = "is type int but holds an integer outside int64"
    if ptypes.is_bool_dtype(s.dtype):
        _refuse(spec, col, "is type int but holds booleans", s, ~miss)
    if ptypes.is_integer_dtype(s.dtype):
        if ptypes.is_unsigned_integer_dtype(s.dtype):
            bad = (s.astype("UInt64") > hi).fillna(False).to_numpy(dtype=bool)
            if bad.any():
                _refuse(spec, col, outside, s, bad)
        return s
    if not ptypes.is_float_dtype(s.dtype):
        kind = _kind_of(s[~miss])
        if kind == "empty":
            return pd.Series(pd.NA, index=s.index, dtype="Int64")
        if kind not in ("integer", "floating", "mixed-integer-float"):
            bad = _not_numbers(s, miss)
            _refuse(spec, col, "is type int but holds " + _what(s, bad), s, bad)
        if kind == "integer":
            num = pd.to_numeric(s[~miss])  # uint64 or float64 where a value is beyond int64
            if num.dtype != np.int64:
                bad = np.zeros(len(s), dtype=bool)
                bad[np.flatnonzero(~miss.to_numpy())] = [not lo <= int(v) <= hi
                                                         for v in s[~miss]]
                if bad.any():
                    _refuse(spec, col, outside, s, bad)
            out = pd.Series(pd.NA, index=s.index, dtype="Int64")
            out[~miss] = num.astype("int64")
            return out
        s = pd.to_numeric(s.where(~miss)).astype("float64")
    vals = s.to_numpy(dtype="float64", na_value=np.nan)
    with np.errstate(invalid="ignore"):  # the remainder of an infinity is NaN
        bad = ~np.isnan(vals) & (np.mod(vals, 1) != 0)
    if bad.any():
        _refuse(spec, col, "is type int but holds fractions or infinities", s, bad)
    bad = ~np.isnan(vals) & (np.abs(vals) >= _FLOAT_EXACT_INT)
    if bad.any():
        _refuse(spec, col, "is type int but holds a float of 2^53 or more, which may not be "
                "the integer it stood for (hold such a count as an integer)", s, bad)
    return s.astype("Int64")


def _float_column(spec, col, s):
    """float64, NaN for a missing value, -0.0 as 0.0."""
    miss = s.isna()
    if ptypes.is_bool_dtype(s.dtype):
        _refuse(spec, col, "is type float but holds booleans", s, ~miss)
    if not ptypes.is_numeric_dtype(s.dtype) or isinstance(s.dtype, pd.CategoricalDtype):
        kind = _kind_of(s[~miss])
        if kind not in ("integer", "floating", "mixed-integer-float", "empty"):
            bad = _not_numbers(s, miss)
            _refuse(spec, col, "is type float but holds " + _what(s, bad), s, bad)
        s = pd.to_numeric(s.where(~miss))
    out = pd.Series(s.to_numpy(dtype="float64", na_value=np.nan) + 0.0, index=s.index)
    return _share_as_written(spec, col, out) if spec.is_share(col) else out


def _share_as_written(spec, col, out):
    """A share column judged by the values it will be written as. A value
    outside 0 to 1 by up to qc_schema.SHARE_RESIDUE, a rounding residue, is
    written as the end of the range; a value that six significant figures write
    inside the range (1.0000001 is written 1) passes. Refuses any other value
    outside the range."""
    lo, hi = qc_schema.SHARE_RANGE
    vals = out.to_numpy()
    outside = ~np.isnan(vals) & ((vals < lo) | (vals > hi))
    if not outside.any():
        return out
    ends = np.clip(vals, lo, hi)
    residue = outside & (np.abs(vals - ends) <= qc_schema.SHARE_RESIDUE)
    judge = np.flatnonzero(outside & ~residue)
    written = np.array([float(FLOAT_FORMAT % v) for v in vals[judge]])
    bad = np.zeros(len(vals), dtype=bool)
    bad[judge] = (written < lo) | (written > hi)
    if bad.any():
        _refuse(spec, col, "is a share but holds a value outside 0 to 1", out, bad)
    return pd.Series(np.where(residue, ends, vals), index=out.index)


def _bool_column(spec, col, s):
    """The words true, false and "", as a categorical of one byte per row."""
    miss = s.isna().to_numpy()
    if not ptypes.is_bool_dtype(s.dtype) and not miss.all():
        if _kind_of(s[~miss]) != "boolean":
            bad = ~miss & np.array([not isinstance(v, (bool, np.bool_))
                                    for v in s.to_numpy(dtype=object)], dtype=bool)
            _refuse(spec, col, "is type bool but holds something else", s, bad)
    codes = np.where(miss, 2, s.to_numpy(dtype=bool, na_value=False)).astype(np.int8)
    return pd.Series(pd.Categorical.from_codes(codes, categories=_BOOL_WORDS), index=s.index)


def _text_column(spec, col, s):
    """Text, "" for a missing value. Refuses a number (an id read as a number
    loses its leading zeros), a tab, a line break or a NUL character (pandas 2
    reads text only up to a NUL), a missing-value word outside a `_raw` column
    and a category word the dictionary does not list."""
    miss = s.isna()
    if not miss.all() and _kind_of(s[~miss]) != "string":
        bad = ~miss.to_numpy() & np.array([not isinstance(v, str) for v in s.to_numpy(
            dtype=object)], dtype=bool)
        _refuse(spec, col, "is text (id or category) but holds a value that is not "
                "text; read ids as text (qc_io.read_table)", s, bad)
    out = s if s.dtype == object else s.astype(object)
    if miss.any():
        out = out.where(~miss, "")
    bad = out.str.contains("[\t\n\r\x00]", regex=True).to_numpy(dtype=bool)
    if bad.any():
        _refuse(spec, col, "holds a tab, a line break or a NUL character", out, bad)
    if spec.checks_na_words(col):
        bad = out.isin(sorted(qc_schema.NA_WORDS))
        if bad.any():
            _refuse(spec, col, "holds a word that reads as a missing value (write it "
                    "empty; only a _raw column keeps a tool's NA)", out, bad)
    if spec.types[col] == "category":
        listed = sorted(spec.values[col])
        bad = (out != "") & ~out.isin(listed)
        if bad.any():
            _refuse(spec, col, "holds a category word the dictionary does not list ("
                    + "|".join(listed) + ")", out, bad)
    return out


_COLUMN = {"int": _int_column, "float": _float_column, "bool": _bool_column,
           "id": _text_column, "category": _text_column}


def _filled(s):
    return s.notna().to_numpy() if ptypes.is_numeric_dtype(s.dtype) else (s != "").to_numpy()


def _key_values(spec, cols):
    """One array per key position: the filled column's value (an int part as
    int64, any other as text). Raises when a part is empty or two columns of a
    shared position are filled."""
    keys = []
    for pos in spec.key:
        filled = np.vstack([_filled(cols[c]) for c in pos]).sum(axis=0)
        for n, what in [(0, "empty key part"), (2, "more than one of")]:
            bad = filled == 0 if n == 0 else filled > 1
            if bad.any():
                raise ValueError(f"table {spec.name}: {what} " + "|".join(pos) + " on "
                                 f"{int(bad.sum())} row(s), first row {int(np.argmax(bad))}")
        value = cols[pos[0]]
        for c in pos[1:]:
            value = value.where(_filled(value), cols[c])
        keys.append(value.to_numpy(dtype="int64") if spec.types[pos[0]] == "int"
                    else value.to_numpy(dtype=object))
    return keys


def _check_pairs(spec, cols):
    for c1, c2 in spec.pairs:
        a, b = cols[c1], cols[c2]
        both = _filled(a) & _filled(b)
        if spec.types[c1] == "int":
            later = both & (a.fillna(0).to_numpy() > b.fillna(0).to_numpy())
        else:
            later = both & (a.to_numpy(dtype=object) > b.to_numpy(dtype=object))
        if later.any():
            i = int(np.argmax(later))
            raise ValueError(f"table {spec.name}: pair {c1}, {c2} not sorted on "
                             f"{int(later.sum())} row(s), first {a.iloc[i]!r} after "
                             f"{b.iloc[i]!r}; write the smaller as {c1}")


def write_table(df, path, table=None, dictionary=None):
    """Write a QC table by the dictionary and return its number of rows. The
    table is named by its file (`cells.pileup.tsv.gz` is `cells.pileup`), as
    the check names it; `table`, when given, must be that name.

    Columns go key-first; rows are sorted by the key (an int part as a number,
    text in code-point order, which is C locale byte order); booleans are
    `true`/`false`, a missing value is "", floats have six significant figures
    and -0.0 is written 0; lines end in `\\n`. A `.gz` path gets gzip with
    mtime 0 and no file name in its header. The file is written to a temporary
    name beside the target and renamed, so a reader never sees half a table.

    It refuses (ValueError, naming the column and the first bad value) every
    table the check would fail: columns that are not the dictionary's or that
    repeat, a value that does not fit its type, an integer outside int64, an id
    held as a number, a tab, a line break or a NUL character, a missing-value
    word outside a `_raw` column, a category word not listed, a share that would
    be written outside 0 to 1, an empty key part, two filled columns at one key
    position, a key written twice and a symmetric pair written in reverse. It
    refuses as well a float of 2^53 or more in an int column, which may not be
    the integer it stood for. A share outside 0 to 1 by a rounding residue (up
    to qc_schema.SHARE_RESIDUE) is written as 0 or 1. It does not check what
    the values mean: a count, a share or a status that is wrong for the data is
    written as given.

    Memory stays near that of the frame: a column is copied only where its
    type needs converting, and pandas formats the sorted rows in chunks of
    CHUNK_ROWS.
    """
    path = Path(path)
    name = table_name(path)
    if table is not None and table != name:
        raise ValueError(f"table {table}: the file {path.name} is table {name} by its "
                         "name, which is the table the check holds it to")
    spec = table_spec(name, dictionary)
    repeated = sorted({str(c) for c in df.columns[df.columns.duplicated()]})
    if repeated:
        raise ValueError(f"table {spec.name}: column(s) {repeated} appear more than once")
    have, want = set(df.columns), set(spec.columns)
    if have != want:
        raise ValueError(f"table {spec.name}: columns not in the dictionary "
                         f"{sorted(have - want)}; dictionary columns missing "
                         f"{sorted(want - have)}")
    # Each column on a fresh positional index, without copying its values
    # (reset_index would copy the whole frame).
    cols = {c: _COLUMN[spec.types[c]](spec, c, pd.Series(df[c].array, copy=False))
            for c in spec.ordered_columns}
    _check_pairs(spec, cols)
    n = len(df)
    order = np.arange(n)
    if n:
        keys = _key_values(spec, cols)
        order = pd.DataFrame({i: k for i, k in enumerate(keys)}).sort_values(
            list(range(len(keys))), kind="mergesort").index.to_numpy()
        same = np.ones(n - 1, dtype=bool)
        for k in keys:
            ks = k[order]
            same &= ks[1:] == ks[:-1]
        if same.any():
            raise ValueError(f"table {spec.name}: {int(same.sum())} key(s) written twice")
    with _atomic_text(path) as fh:
        fh.write("\t".join(spec.ordered_columns) + "\n")
        for start in range(0, n, CHUNK_ROWS):
            rows = order[start:start + CHUNK_ROWS]
            chunk = pd.DataFrame({c: cols[c].take(rows).array for c in spec.ordered_columns})
            chunk.to_csv(fh, sep="\t", header=False, index=False, lineterminator="\n",
                         quoting=csv.QUOTE_NONE, na_rep="", float_format=FLOAT_FORMAT)
    return n


@contextlib.contextmanager
def _atomic_binary(path):
    """A binary handle to a temporary file beside `path`, renamed onto `path`
    when the block ends without an error and removed otherwise."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix="." + path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as fh:
            yield fh
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(FileNotFoundError):
            os.unlink(tmp)
        raise


@contextlib.contextmanager
def _atomic_text(path):
    """A UTF-8 text handle (no newline translation), gzip-wrapped for `.gz`."""
    with _atomic_binary(path) as raw:
        if str(path).endswith(".gz"):
            gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0,
                               compresslevel=GZIP_LEVEL)
            with gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as fh:
                yield fh
        else:
            with io.TextIOWrapper(raw, encoding="utf-8", newline="") as fh:
                yield fh


def atomic_write_bytes(path, data):
    """Write `data` to `path` through a temporary file beside it and a rename,
    so a reader never sees half a file (a run record, for one)."""
    with _atomic_binary(path) as fh:
        fh.write(data)


# --------------------------------------------------------------------------- #
# Writing a JSON record
# --------------------------------------------------------------------------- #
def write_json(path, record):
    """Write `record` (dicts, lists, text, numbers, booleans and None) as JSON
    whose bytes depend on its content only: keys sorted at every level, two
    spaces of indent, `\\n` line ends and a final `\\n`, ASCII with any other
    character escaped, and no time stamp. Refuses NaN and infinity (ValueError),
    which JSON cannot hold. Written with atomic_write_bytes."""
    text = json.dumps(record, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False)
    atomic_write_bytes(path, (text + "\n").encode("ascii"))


# --------------------------------------------------------------------------- #
# Digests
# --------------------------------------------------------------------------- #
def sha256_bytes(data):
    """sha256 of `data`, as hex."""
    return hashlib.sha256(data).hexdigest()


def _content_blocks(path):
    """The content of a file in blocks of 1 MiB, decompressed for a `.gz` file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        yield from iter(lambda: fh.read(1 << 20), b"")


def sha256_file(path):
    """sha256 of a file's content, decompressed for a `.gz` file: the digest of
    record for a compressed table, since gzip's bytes differ between zlib
    builds. Equals `zcat FILE | sha256sum` (or `sha256sum FILE`); a file of
    several gzip members digests as their content joined. It reads the file in
    blocks and does not check what the content is."""
    h = hashlib.sha256()
    for block in _content_blocks(path):
        h.update(block)
    return h.hexdigest()


def sha256_and_lines(path):
    """(sha256_file(path), the number of `\\n` in the same content), from one
    read of the file. A last line without `\\n` is not counted."""
    h, n = hashlib.sha256(), 0
    for block in _content_blocks(path):
        h.update(block)
        n += block.count(b"\n")
    return h.hexdigest(), n


# --------------------------------------------------------------------------- #
# The engines' barcode axes
# --------------------------------------------------------------------------- #
def read_lines(path):
    """The lines of a text file (`.gz` aware), in file order, without their
    line ends. A last line without `\\n` is kept; a blank line is kept as ""."""
    with _open_text(path) as fh:
        return fh.read().splitlines()


def read_barcode_list(path):
    """The barcodes of a one-barcode-per-line file, in file order: the
    capture's list (captures.csv `barcodes`), the empty-droplet selection, and
    the barcode axis of cellsnp-lite (cellSNP.samples.tsv) and of the
    souporcell engine (barcodes.tsv). Nothing is sorted, removed or checked."""
    return read_lines(path)


def read_popscle_barcodes(path):
    """The barcode axis of popscle's merged pileup.cel.gz: its BARCODE column
    in file order, which is the order of its #DROPLET_ID numbers. popscle lists
    a barcode only when one of its reads passed the pileup's read filters."""
    cel = pd.read_csv(path, sep="\t", dtype=str, usecols=["BARCODE"],
                      keep_default_na=False, na_filter=False, quoting=csv.QUOTE_NONE)
    return cel["BARCODE"].tolist()


# --------------------------------------------------------------------------- #
# The engines' row axes
# --------------------------------------------------------------------------- #
def count_leading_lines(path, prefix="#"):
    """The number of lines at the top of a file (`.gz` aware) that start with
    `prefix`: a VCF's header, a popscle file's header line."""
    n = 0
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith(prefix):
                break
            n += 1
    return n


def _upper(cat):
    """A categorical of allele strings with its words in upper case."""
    words, inverse = np.unique(np.asarray(cat.cat.categories.astype(str).str.upper(),
                                          dtype=object), return_inverse=True)
    codes = np.where(cat.cat.codes.to_numpy() < 0, -1,
                     inverse.astype(np.int32)[cat.cat.codes.to_numpy()])
    return pd.Series(pd.Categorical.from_codes(codes, categories=pd.Index(words, dtype=object)),
                     index=cat.index)


def read_vcf_sites(path, chunk_rows=1_000_000):
    """The records of a VCF (plain, gzip or BGZF) in file order, as a frame of
    chrom, pos, ref and alt: CHROM and POS as written, REF and ALT in upper
    case, text as categoricals. Reads cellsnp-lite's cellSNP.base.vcf.gz, the
    souporcell engine's variants.vcf and a panel VCF. Line n of the frame is
    record n of the file."""
    head = count_leading_lines(path)
    cols = {0: "chrom", 1: "pos", 3: "ref", 4: "alt"}
    try:
        reader = pd.read_csv(path, sep="\t", header=None, skiprows=head, usecols=list(cols),
                             dtype={0: "category", 1: "int64", 3: "category", 4: "category"},
                             keep_default_na=False, na_filter=False, quoting=csv.QUOTE_NONE,
                             engine="c", chunksize=chunk_rows)
        parts = [c.rename(columns=cols) for c in reader]
    except pd.errors.EmptyDataError:
        parts = []
    if not parts:
        empty = pd.Categorical([], categories=pd.Index([], dtype=object))
        return pd.DataFrame({"chrom": empty, "pos": np.zeros(0, np.int64), "ref": empty,
                             "alt": empty.copy()})
    union = pd.api.types.union_categoricals
    out = pd.DataFrame({
        "chrom": union([p["chrom"] for p in parts]),
        "pos": np.concatenate([p["pos"].to_numpy() for p in parts]),
        "ref": union([p["ref"] for p in parts]),
        "alt": union([p["alt"] for p in parts]),
    })
    out["ref"], out["alt"] = _upper(out["ref"]), _upper(out["alt"])
    return out


def vcf_line_hashes(path, chunk_rows=100_000):
    """A 64-bit hash of each record line of a VCF as written (every column, its
    line end left out), in file order, as uint64. Two lines with equal text
    have equal hashes; a caller that matches lines on them also matches the
    allele columns, so two different records would have to share CHROM, POS,
    REF, ALT and a hash. Reads the file in chunks of `chunk_rows` lines, since
    a line holds every sample column; no line is kept."""
    head = count_leading_lines(path)
    out = []
    try:
        reader = pd.read_csv(path, sep="\x1f", header=None, skiprows=head, names=["line"],
                             dtype={"line": object}, keep_default_na=False, na_filter=False,
                             quoting=csv.QUOTE_NONE, engine="c", chunksize=chunk_rows)
        for chunk in reader:
            out.append(pd.util.hash_array(chunk["line"].to_numpy(dtype=object)))
    except pd.errors.EmptyDataError:
        pass
    return np.concatenate(out) if out else np.zeros(0, np.uint64)


def read_popscle_var(path):
    """popscle's merged pileup.var.gz in file order: popscle_snp_id (its
    #SNP_ID as written, numbered from 0, the id pileup.plp.gz uses), chrom,
    pos, and ref and alt in upper case."""
    var = pd.read_csv(path, sep="\t", usecols=["#SNP_ID", "CHROM", "POS", "REF", "ALT"],
                      dtype={"#SNP_ID": "int64", "CHROM": "category", "POS": "int64",
                             "REF": "category", "ALT": "category"},
                      keep_default_na=False, na_filter=False, quoting=csv.QUOTE_NONE)
    out = pd.DataFrame({"popscle_snp_id": var["#SNP_ID"].to_numpy(), "chrom": var["CHROM"],
                        "pos": var["POS"].to_numpy()})
    out["ref"], out["alt"] = _upper(var["REF"]), _upper(var["ALT"])
    return out


# --------------------------------------------------------------------------- #
# Reading a table
# --------------------------------------------------------------------------- #
def read_table(path, table=None, dictionary=None):
    """Read a QC table and cast its columns from the dictionary.

    id and category columns stay text (a donor id of digits is never a
    number), "" for a missing value; their dtype is object under pandas 2 and
    str under pandas 3. int columns become Int64 and float columns float64,
    with a missing value as NA. bool columns become pandas' nullable boolean.
    A column the dictionary does not list stays text.

    It does not check the table: the key, the row order, missing-value words
    and listed categories are the table check's (check_qc_tables.py). It
    raises only where a value cannot be cast: a word in an int, float or bool
    column.
    """
    spec = table_spec(table or table_name(path), dictionary)
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False,
                     quoting=csv.QUOTE_NONE)
    for col in df.columns:
        kind = spec.types.get(col)
        s = df[col]
        if kind == "int":
            df[col] = pd.to_numeric(s.where(s != ""),
                                    dtype_backend="numpy_nullable").astype("Int64")
        elif kind == "float":
            df[col] = pd.to_numeric(s.where(s != "")).astype("float64")
        elif kind == "bool":
            bad = ~s.isin(["true", "false", ""])
            if bad.any():
                raise ValueError(f"{path}: column {col} holds a value other than true, "
                                 f"false or empty: {s[bad].iloc[0]!r}")
            df[col] = s.map({"true": True, "false": False, "": pd.NA}).astype("boolean")
    return df


# --------------------------------------------------------------------------- #
# MatrixMarket coordinate files, streamed
# --------------------------------------------------------------------------- #
class MtxHeader:
    """field: integer, real or pattern; n_rows, n_cols, n_entries from the size
    line; n_header_lines: lines before the first entry."""

    def __init__(self, field, n_rows, n_cols, n_entries, n_header_lines):
        self.field = field
        self.n_rows = n_rows
        self.n_cols = n_cols
        self.n_entries = n_entries
        self.n_header_lines = n_header_lines


def _open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_mtx_header(path):
    """The MtxHeader of a MatrixMarket coordinate file (`.gz` aware). Raises
    ValueError on a file that is not one or has no size line."""
    with _open_text(path) as fh:
        banner = fh.readline()
        parts = banner.split()
        if len(parts) < 5 or parts[0] != "%%MatrixMarket" or parts[2] != "coordinate":
            raise ValueError(str(path) + ": not a MatrixMarket coordinate file")
        n = 1
        for line in fh:
            n += 1
            if line.startswith("%") or not line.strip():
                continue
            size = line.split()
            return MtxHeader(parts[3], int(size[0]), int(size[1]), int(size[2]), n)
    raise ValueError(str(path) + ": no size line")


def iter_mtx(path, chunk_size=1_000_000, values="int"):
    """Yield (row, col, value) numpy arrays of up to `chunk_size` entries, in
    file order, with 1-based rows and columns as written. A 30-million-entry
    matrix is read in pieces, never whole. values="int" gives int64 values and
    raises ValueError on a fraction; values="float" gives float64 as written.

    It does not validate the matrix: an entry count that differs from the size
    line, a row or a column outside the stated dimensions and a repeated entry
    pass as they are, and a `pattern` matrix (no value column) gives missing
    values, which values="int" refuses as not integers. A caller that relies on
    the entries checks them against the size line and against the files that
    name the matrix's rows and columns.
    """
    header = read_mtx_header(path)
    try:
        reader = pd.read_csv(
            path,
            sep=r"\s+",
            header=None,
            names=["row", "col", "value"],
            skiprows=header.n_header_lines,
            dtype={"row": "int64", "col": "int64", "value": "float64"},
            chunksize=chunk_size,
            engine="c",
        )
    except pd.errors.EmptyDataError:
        return
    with reader:
        for chunk in reader:
            if not len(chunk):
                continue
            row = chunk["row"].to_numpy()
            col = chunk["col"].to_numpy()
            val = chunk["value"].to_numpy()
            if values == "int":
                if not np.all(np.mod(val, 1) == 0):
                    raise ValueError(str(path) + ": a value is not an integer")
                val = val.astype("int64")
            yield row, col, val
