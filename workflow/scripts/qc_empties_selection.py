"""How one capture's empty droplets were chosen (rule qc_empties_selection, and
the empties set's `selection` block of run.json).

select_empty_barcodes (rules/empties.smk) picks a capture's empty droplets:
the barcodes of the Cell Ranger raw matrix outside the capture's barcode list
(the sheet's `barcodes` column) whose gene-expression UMI total lies in its
window, both ends included. It keeps the selected list and a one-row
summary.csv, which records the window it used, and discards every barcode's
total. Rule qc_empties_selection reads what the selector read, the raw matrix
and the barcode list, takes the window from summary.csv, counts each barcode's
UMIs again in the same way, and writes under
<outs.qc>/<platform>/<capture_id>/empties/:

  droplets.pileup.empties.tsv.gz  One row per barcode of the raw matrix with at
                                  least the window's lower bound of UMIs, and
                                  per barcode of the list that the raw matrix
                                  holds: its UMIs, whether it is in the list,
                                  in the window and selected.
  umi_bins.pileup.empties.tsv     Every barcode of the raw matrix by UMI bin
                                  (1, 2, 5 per decade, with the window's edges
                                  added), inside and outside the list.

The run record (qc_run_record.py) calls selection_block() for the empties set:
the window and the feature types counted, the raw matrix's axes, the barcodes
and UMIs below, in and above the window, the window's share of the UMIs outside
the list, and two checks against the selector's kept files. The run record
itself digests the selected list and checks the empties pileup's barcode axis
against it.

The totals follow the selector line for line: only rows of the features file
whose third column is "Gene Expression" are counted (antibody capture, CRISPR
guide capture, multiplexing capture and any other type are left out), and every
row is counted when the features file has no type column. A check that fails is
a recorded value and never stops a job. Every column is defined in
workflow/schemas/qc_columns.tsv.

Outside Snakemake:
  python qc_empties_selection.py CAPTURE_ID RAW_MATRIX_DIR BARCODE_LIST \\
      SUMMARY OUT_DROPLETS OUT_BINS
"""

import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import qc_io

GEX = "Gene Expression"
CHUNK = 10_000_000  # matrix entries read at a time, as the selector reads them
# Bin edges per decade; the window's two edges (its lower bound and one past its
# upper bound) are added, so every bin lies wholly inside or outside it.
BIN_STEPS = (1, 2, 5)
# The selector's summary.csv fields the selection block computes again from the
# two tables and the capture's list (the window itself is read from it).
SUMMARY_FIELDS = ["n_raw_barcodes", "n_cell_barcodes", "n_cell_barcodes_in_window",
                  "n_selected", "total_umis_selected"]


# --------------------------------------------------------------------------- #
# Reading, as select_empty_barcodes.py reads
# --------------------------------------------------------------------------- #
def first_existing(d, names):
    for n in names:
        if (d / n).exists():
            return d / n
    raise FileNotFoundError(f"none of {names} in {d}")


def read_selector_lines(path):
    """A tab-separated file without a header, every value as text: the
    selector's own reader of the raw matrix's axes and of the barcode list."""
    return pd.read_csv(path, sep="\t", header=None, dtype=str)


def raw_matrix_files(raw_dir):
    """(matrix, barcodes, features) of a raw matrix folder, as the selector
    finds them."""
    raw = Path(raw_dir)
    return (first_existing(raw, ["matrix.mtx.gz", "matrix.mtx"]),
            first_existing(raw, ["barcodes.tsv.gz", "barcodes.tsv"]),
            first_existing(raw, ["features.tsv.gz", "features.tsv", "genes.tsv"]))


def counted_features(feats):
    """Which rows of the features table count: Gene Expression rows, or every
    row when the file has no type column (an old genes.tsv)."""
    if feats.shape[1] >= 3:
        return (feats[2] == GEX).to_numpy()
    return np.ones(len(feats), dtype=bool)


def gex_totals(raw_dir):
    """(barcodes, totals) of a raw matrix folder, as select_empty_barcodes
    counts them: barcodes in the matrix's column order and the int64 UMI total
    of each over the counted features."""
    mtx, bc_file, feat_file = raw_matrix_files(raw_dir)
    bcs = read_selector_lines(bc_file)[0].to_numpy()
    feats = read_selector_lines(feat_file)
    keep_feature = counted_features(feats)
    with (gzip.open(mtx, "rt") if mtx.suffix == ".gz" else open(mtx)) as fh:
        n_header = 0
        for line in fh:
            n_header += 1
            if not line.startswith("%"):
                n_feat, n_bc, _ = (int(x) for x in line.split())
                break
    if n_feat != len(feats) or n_bc != len(bcs):
        raise ValueError(
            f"{mtx}: dims {n_feat}x{n_bc} don't match {len(feats)} features x {len(bcs)} barcodes"
        )
    totals = np.zeros(n_bc, dtype=np.int64)
    for chunk in pd.read_csv(mtx, sep=r"\s+", header=None, skiprows=n_header,
                             dtype=np.int64, chunksize=CHUNK, engine="c"):
        f, b, v = (chunk[i].to_numpy() for i in (0, 1, 2))
        m = keep_feature[f - 1]
        totals += np.bincount(b[m] - 1, weights=v[m], minlength=n_bc).astype(np.int64)
    return bcs, totals


def selector_window(summary_path):
    """The window select_empty_barcodes used, from its summary.csv:
    [umi_window_min, umi_window_max]."""
    s = pd.read_csv(summary_path, dtype=str, keep_default_na=False).iloc[0]
    return [int(s["umi_window_min"]), int(s["umi_window_max"])]


# --------------------------------------------------------------------------- #
# The two tables (rule qc_empties_selection)
# --------------------------------------------------------------------------- #
def bin_edges(max_total, lo, hi):
    """The lower bounds of the UMI bins up to the one that holds max_total, and
    the bound after the last: 0, then 1, 2 and 5 times each power of ten, with
    lo and hi + 1 added."""
    edges = {0, lo, hi + 1}
    p = 1
    while p <= max(max_total, hi + 1) * 10:
        edges.update(s * p for s in BIN_STEPS)
        p *= 10
    edges = sorted(e for e in edges if e >= 0)
    last = max(i for i, e in enumerate(edges) if e <= max(max_total, 0))
    return edges[:last + 2]


def umi_bins(capture_id, totals, in_list, lo, hi):
    """One row per UMI bin from 0 to the bin of the largest total, empty bins
    included."""
    edges = np.array(bin_edges(int(totals.max(initial=0)), lo, hi), dtype=np.int64)
    which = np.searchsorted(edges, totals, side="right") - 1
    n_bins = len(edges) - 1
    out = {"capture_id": [capture_id] * n_bins, "umi_bin_lo": edges[:-1],
           "umi_bin_hi": edges[1:] - 1}
    out["bin_in_window"] = (out["umi_bin_lo"] >= lo) & (out["umi_bin_hi"] <= hi)
    for name, mask in [("outside_list", ~in_list), ("in_list", in_list)]:
        out["n_barcodes_" + name] = np.bincount(which[mask], minlength=n_bins).astype(np.int64)
        out["n_umi_" + name] = np.bincount(which[mask], weights=totals[mask],
                                           minlength=n_bins).astype(np.int64)
    return pd.DataFrame(out)


def main(capture_id, raw_matrix, barcode_list, summary_path, out_droplets, out_bins,
         log=sys.stderr):
    def note(msg):
        print(msg, file=log, flush=True)

    lo, hi = selector_window(summary_path)
    bcs, totals = gex_totals(raw_matrix)
    cells = set(read_selector_lines(barcode_list)[0])
    in_list = pd.Series(bcs).isin(cells).to_numpy()
    in_window = (totals >= lo) & (totals <= hi)
    selected = in_window & ~in_list
    rows = (totals >= lo) | in_list  # at least the lower bound, or in the list
    droplets = pd.DataFrame({
        "capture_id": capture_id,
        "barcode": bcs[rows],
        "n_umi_gex": totals[rows],
        "in_barcode_list": in_list[rows],
        "in_window": in_window[rows],
        "is_selected": selected[rows],
    })
    n_droplets = qc_io.write_table(droplets, out_droplets)
    n_bins = qc_io.write_table(umi_bins(capture_id, totals, in_list, lo, hi), out_bins)
    note(f"window [{lo}, {hi}] from the selector's summary; {len(bcs)} raw barcodes; "
         f"droplet table {n_droplets} rows; UMI bins {n_bins}; selected {int(selected.sum())}")


# --------------------------------------------------------------------------- #
# The empties set's `selection` block of run.json (called by qc_run_record.py)
# --------------------------------------------------------------------------- #
def raw_matrix_facts(raw_dir):
    """The raw matrix's axes and size line, without reading its entries: the
    barcodes and features, the features counted, every feature type with its
    number of features, the entries the size line gives, and the digests of
    the barcodes and features files (decompressed)."""
    mtx, bc_file, feat_file = raw_matrix_files(raw_dir)
    feats = read_selector_lines(feat_file)
    has_type = feats.shape[1] >= 3
    types = feats[2].value_counts().sort_index() if has_type else pd.Series(dtype=int)
    bc_sha, n_bc = qc_io.sha256_and_lines(bc_file)
    size = qc_io.read_mtx_header(mtx)
    return {
        "n_barcodes": n_bc,
        "n_features": len(feats),
        "n_features_counted": int(counted_features(feats).sum()),
        "feature_type_column": bool(has_type),
        "feature_types": {str(k): int(v) for k, v in types.items()},
        "n_entries": int(size.n_entries),
        "size_line_equals_axes": bool(size.n_rows == len(feats) and size.n_cols == n_bc),
        "barcodes_sha256": bc_sha,
        "features_sha256": qc_io.sha256_file(feat_file),
    }


def is_sorted(values):
    return all(a < b for a, b in zip(values, values[1:]))


def share(num, den):
    """num / den to six significant figures, None when den is 0."""
    return float("%.6g" % (num / den)) if den else None


def selection_block(droplets_path, bins_path, summary_path, raw_matrix, barcode_list,
                    kept, config_window):
    """The facts of the selection, from the two tables of qc_empties_selection,
    the selector's summary.csv, the raw matrix's axes and the capture's list.
    kept: the selector's barcodes.tsv.gz as read; config_window: the window the
    config gives now. Every check is a recorded value."""
    lo, hi = selector_window(summary_path)
    d = qc_io.read_table(droplets_path)
    b = qc_io.read_table(bins_path)
    listed = read_selector_lines(barcode_list)[0]
    cells = set(listed)
    in_list = d["in_barcode_list"].to_numpy(dtype=bool)
    in_window = d["in_window"].to_numpy(dtype=bool)
    sel = d["is_selected"].to_numpy(dtype=bool)
    umi = d["n_umi_gex"].to_numpy(dtype=np.int64)
    raw = raw_matrix_facts(raw_matrix)

    def part(side, rows):
        return {"n_barcodes": int(b.loc[rows, "n_barcodes_" + side].sum()),
                "n_umi": int(b.loc[rows, "n_umi_" + side].sum())}

    below = (b["umi_bin_hi"] < lo).to_numpy()
    inside = b["bin_in_window"].to_numpy(dtype=bool)
    above = (b["umi_bin_lo"] > hi).to_numpy()
    counts = {side: {"below_window": part(side, below), "in_window": part(side, inside),
                     "above_window": part(side, above)}
              for side in ("outside_list", "in_list")}
    out = counts["outside_list"]
    umi_in = out["in_window"]["n_umi"]
    umi_from_lo = umi_in + out["above_window"]["n_umi"]
    umi_all = umi_from_lo + out["below_window"]["n_umi"]

    recomputed = sorted(d.loc[sel, "barcode"])
    sk, sr = set(kept), set(recomputed)
    n_raw = int(b["n_barcodes_outside_list"].sum() + b["n_barcodes_in_list"].sum())
    found = {"n_raw_barcodes": n_raw, "n_cell_barcodes": len(cells),
             "n_cell_barcodes_in_window": int((in_list & in_window).sum()),
             "n_selected": int(sel.sum()), "total_umis_selected": int(umi[sel].sum())}
    s = pd.read_csv(summary_path, dtype=str, keep_default_na=False).iloc[0]
    differ = []
    for field in SUMMARY_FIELDS:
        try:
            same = int(s[field]) == found[field]
        except (KeyError, ValueError):
            same = False
        if not same:
            differ.append(field)
    n_in_raw = int(in_list.sum())
    return {
        "method": "umi_window",
        "umi_window": [lo, hi],
        "umi_window_source": "select_empty_barcodes summary.csv",
        "umi_window_includes_ends": True,
        "config_umi_window_status": "same" if list(config_window) == [lo, hi] else "differs",
        "feature_types_counted": [GEX] if raw["feature_type_column"] else "all",
        "leaves_out": "barcode_list",
        "raw_matrix": raw,
        "barcode_list": {"n_rows": len(listed), "n_barcodes": len(cells),
                         "n_in_raw_matrix": n_in_raw,
                         "n_not_in_raw_matrix": len(cells) - n_in_raw},
        "counts": counts,
        "share_umi_in_window": {
            "of_outside_list_from_lower_bound": share(umi_in, umi_from_lo),
            "of_outside_list": share(umi_in, umi_all),
        },
        "checks": {
            "selector_list": {
                "status": "equal" if sk == sr and len(sk) == len(kept) else "differ",
                "n_barcodes_selector": len(kept),
                "n_barcodes_recomputed": len(recomputed),
                "n_only_selector": len(sk - sr),
                "n_only_recomputed": len(sr - sk),
                "is_sorted_selector": is_sorted(list(kept)),
                "same_order": list(kept) == recomputed,
            },
            "selector_summary": {"status": "differ" if differ else "equal",
                                 "fields": SUMMARY_FIELDS, "fields_that_differ": differ},
        },
    }


if "snakemake" in globals():
    snakemake = snakemake  # noqa: F821  (injected by Snakemake)
    with open(snakemake.log[0], "w") as _log:
        main(
            snakemake.wildcards.capture_id,
            snakemake.input.raw_matrix,
            snakemake.input.cell_barcodes,
            snakemake.input.summary,
            snakemake.output.droplets,
            snakemake.output.umi_bins,
            log=_log,
        )
elif __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:7])
