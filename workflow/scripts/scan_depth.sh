#!/bin/bash
# The read depth that the covered-variant scan (scripts/covered_variants.sh)
# judges for each record of a site VCF, and the depth at the record's own
# bases. It feeds the QC table panel_records.pileup.scan.tsv.gz (rules/qc.smk,
# rules souporcell_scan_depth and souporcell_scan_depth_table).
#
# The scan reads depth with `samtools depth -d 0 -b BED BAM` at the positions
# each record is tested at, keeps the ones in range and deletes the depth.
# This script runs the same samtools call, with the same flags, on the same BAM
# and VCF, over depth positions POS-1 .. POS+L-1 of each record, where L is the
# length of REF:
#  * POS-1 .. POS+L-2 are the positions the scan tests, one base before the
#    record (see covered_variants.sh). A SNV at chr1:1000 is tested at
#    chr1:999. Positions below 1 are left out, as in the scan, so a record at
#    POS 1 is tested from position 1 on, and at none when its REF has one base.
#  * POS .. POS+L-1 are the record's own bases.
#
# What samtools depth counts and reports (bam2depth.c, add_depth, in 1.22):
#  * Reads of every barcode of the BAM, those with no corrected barcode
#    included, except reads with UNMAP, SECONDARY, QCFAIL or DUP set (the
#    default of -G). There is no minimum mapping or base quality. A read does
#    not count at a base its alignment deletes (D) or skips (N).
#  * A position inside the span of at least one counted read, from its first
#    to its last aligned base. A position spanned only by a deletion or a
#    splice gap is reported at depth 0. A position no counted read spans is not
#    reported, so the scan never finds it in range, whatever MIN_COV.
#
# A position is in range when MIN_COV <= depth < MAX_COV, as in the scan. The
# scan writes a record once for each maximal run of consecutive in-range
# positions among its tested positions, and this script counts those runs
# with the scan's own test. A record the scan drops has 0 runs, and a deletion
# it writes twice has 2.
#
# Records the scan refuses (a symbolic first ALT such as <DEL>, or POS < 1) are
# counted and get no line, and nothing stops: the scan stops on them, but a
# panel piled before the scan was replaced may hold them. BusyBox awk 1.36.1,
# in the samtools 1.22 image, reads a POS of 0100 as 100 and one of 0x10 as 16,
# the same way in both scripts.
#
# Output (bgzip-compressed, tab-separated): five `#name<TAB>value` lines
# (samtools_version, min_cov, max_cov, n_panel_records, n_records_not_testable),
# a header line, then one line per record with at least one reported position,
# in the VCF's record order. A record is keyed by panel_record_idx, its 1-based
# row among all the VCF's records, those it cannot test included. A count over
# reported positions is empty when none is reported, and n_reads_scan_first is
# empty when the first tested position is not reported. The samtools output is
# held beside OUT while the job runs (10 to 12 million lines for a
# 6-million-record panel) and removed on exit.
#
# Usage: scan_depth.sh BAM VCF MIN_COV MAX_COV OUT
set -euo pipefail
bam=$1
vcf=$2
min_cov=$3
max_cov=$4
out=$5
bed=$out.positions.bed
depth=$out.samtools_depth.txt
count=$out.n_records.txt
trap 'rm -f "$bed" "$depth" "$count"' EXIT

version=$(samtools --version | awk 'NR == 1 { print $2 }')
echo "samtools $version" >&2

# As in covered_variants.sh: bgzip -dc refuses plain text, so the reader is
# chosen from the file's first two bytes (1f 8b for gzip and bgzip).
if [[ "$(od -An -N2 -tx1 "$vcf" | tr -d ' \n')" == 1f8b ]]; then
    read_vcf() { bgzip -dc <"$vcf"; }
else
    read_vcf() { cat "$vcf"; }
fi

# 1. Depth positions POS-1 .. POS+L-1 of each record the scan can test, as BED
#    (0-based, half-open); the number of records and of those it cannot test.
read_vcf | awk -F'\t' -v count="$count" '
    /^#/ { next }
    { n++ }
    $2 < 1 || $5 ~ /^</ {
        skipped++
        next
    }
    {
        s = $2 - 2
        e = $2 - 1 + length($4)
        if (s < 0) s = 0
        if (e > s) print $1 "\t" s "\t" e
    }
    END { print n + 0 "\t" skipped + 0 > count }' >"$bed"
IFS=$'\t' read -r n_records n_not_testable <"$count"
if ((n_not_testable)); then
    echo "records the scan cannot test (symbolic first ALT or POS < 1), left without a line: $n_not_testable" >&2
fi

# 2. The scan's samtools call: every reported position, at any depth.
#    -d 0 lifts the depth cap of samtools before 1.13; later versions have no
#    cap and ignore the option.
if [[ -s "$bed" ]]; then
    samtools depth -d 0 -b "$bed" "$bam" >"$depth"
else
    : >"$depth"
fi
echo "positions reported: $(wc -l <"$depth")" >&2

# 3. One line per record with a reported position.
{
    printf '#samtools_version\t%s\n#min_cov\t%s\n#max_cov\t%s\n' "$version" "$min_cov" "$max_cov"
    printf '#n_panel_records\t%s\n#n_records_not_testable\t%s\n' "$n_records" "$n_not_testable"
    printf 'panel_record_idx\tchrom\tpos\tref\talt\tscan_pos_first'
    printf '\tn_scan_pos_reported\tn_reads_scan_first\tn_reads_scan_min\tn_reads_scan_max'
    printf '\tn_scan_pos_in_range\tn_scan_runs\tn_own_pos\tn_own_pos_reported'
    printf '\tn_reads_own_min\tn_reads_own_max\tn_own_pos_in_range\n'
    read_vcf | awk -F'\t' -v depth="$depth" -v lo="$min_cov" -v hi="$max_cov" '
        BEGIN {
            OFS = "\t"
            while ((getline line < depth) > 0) {
                split(line, f, "\t")
                d[f[1] "\t" f[2]] = f[3] + 0
            }
            close(depth)
        }
        # Over positions a .. b of the record: reported positions, the depth at
        # a, the least and greatest depth, positions in range and runs of
        # consecutive in-range positions (the scan counts its writes this way).
        function measure(a, b,    q, k, v, ok, prev) {
            n_rep = 0
            at_first = mn = mx = ""
            n_in = runs = prev = 0
            for (q = a; q <= b; q++) {
                k = $1 "\t" q
                if (!(k in d)) {
                    prev = 0
                    continue
                }
                v = d[k]
                n_rep++
                if (q == a) at_first = v
                if (mn == "" || v < mn) mn = v
                if (mx == "" || v > mx) mx = v
                ok = v >= lo + 0 && v < hi + 0
                if (ok && !prev) runs++
                if (ok) n_in++
                prev = ok
            }
        }
        /^#/ { next }
        { idx++ }
        # A record the scan cannot test: counted in step 1, no line.
        $2 < 1 || $5 ~ /^</ { next }
        {
            L = length($4)
            # The tested positions, as the scan: POS-1 .. POS+L-2, from 1 on.
            s = $2 - 1
            e = $2 - 2 + L
            if (s < 1) s = 1
            measure(s, e)
            first = e >= s ? s : ""
            scan = n_rep OFS at_first OFS mn OFS mx OFS n_in OFS runs
            reported = n_rep
            # The own bases of the record: POS .. POS+L-1.
            measure($2 + 0, $2 - 1 + L)
            if (reported + n_rep == 0) next
            print idx, $1, $2, $4, $5, first, scan, L, n_rep, mn, mx, n_in
        }'
} | bgzip -c >"$out"
