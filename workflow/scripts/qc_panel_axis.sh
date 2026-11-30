#!/bin/bash
# Read what the QC tables need from the VCF a capture piles at (rule
# qc_panel_axis, in containers.bcftools). It reads the VCF only and changes
# nothing. Three files, for qc_panel_records:
#
#   RECORDS  One line per record, in file order: CHROM, POS, REF, ALT and each
#            sample's GT (bcftools query; "." where a record has no GT). Line n
#            is panel record n. A VCF with no sample column gives the four
#            columns only.
#   SAMPLES  One line per sample column, in column order: the name, then the
#            records where the sample has a DS value and those where it has a
#            GP value. A value of dots and commas only is missing. Both counts
#            are 0 when the header does not declare the tag.
#   SUMMARY  key<TAB>value lines: the record and sample counts, the three panel
#            digests with the bcftools version that wrote the text they cover,
#            the INFO and FORMAT tags the header declares, and the REF check.
#
# The digests are the commands of the run record in UNITS.md, run as written:
#   site_axis_sha256      bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' VCF | sha256sum
#   panel_samples_sha256  bcftools query -l VCF | sha256sum
#   panel_records_sha256  bcftools view -H VCF | sha256sum
# bcftools writes a record out again when it prints it, so a digest compares
# only between runs of one bcftools version; SUMMARY records it. The site-axis
# and records passes also count their lines, and the script stops when either
# count differs from the lines of RECORDS: all three must read the same file.
#
# REF check: with FASTA given (its .fai beside it), `bcftools norm --check-ref w`
# writes one REF_MISMATCH line per record whose REF is not the FASTA's bases
# there. The lines are counted, and the VCF is not changed. With FASTA empty the
# check is recorded as not run (no_reference); when norm stops, as check_failed
# (one contig the FASTA lacks stops it for the whole VCF).
#
# Usage: qc_panel_axis.sh VCF RECORDS SAMPLES SUMMARY [FASTA]
set -euo pipefail
vcf=$1
records=$2
samples=$3
summary=$4
fasta=${5:-}
header=$summary.header.tmp
names=$samples.names.tmp
counts=$samples.counts.tmp
lines=$summary.lines.tmp
trap 'rm -f "$header" "$names" "$counts" "$lines".*' EXIT

bcftools view -h "$vcf" >"$header"
# The IDs of the header's ##INFO or ##FORMAT lines, comma-joined in header order.
declared() {
    { grep "^##$1=<ID=" "$header" || true; } |
        sed "s/^##$1=<ID=\([^,>]*\).*/\1/" | paste -sd, -
}
info_tags=$(declared INFO)
format_tags=$(declared FORMAT)
version=$(bcftools --version | awk 'NR == 1 { b = $2 } NR == 2 { h = $3 } END { print b "+htslib-" h }')

bcftools query -l "$vcf" >"$names"
n_samples=$(($(wc -l <"$names")))
panel_samples_sha256=$(sha256sum <"$names" | cut -d' ' -f1)

gt=""
if ((n_samples > 0)); then gt='[\t%GT]'; fi
bcftools query -f "%CHROM\t%POS\t%REF\t%ALT$gt\n" "$vcf" >"$records"
n_records=$(($(wc -l <"$records")))
# A digest of a pass's text, with the pass's line count written to $lines.<name>
# on the way (awk passes the text through unchanged).
digest() { # name, then the command
    local name=$1
    shift
    "$@" | awk -v f="$lines.$name" '{ print } END { print NR > f }' | sha256sum | cut -d' ' -f1
}
site_axis_sha256=$(digest site_axis bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$vcf")
panel_records_sha256=$(digest records bcftools view -H "$vcf")
for pass in site_axis records; do
    n=$(cat "$lines.$pass")
    if ((n != n_records)); then
        echo "qc_panel_axis.sh: the $pass pass read $n records of $vcf and the record list $n_records" >&2
        exit 1
    fi
done

# Filled DS and GP values per sample, for the tags the header declares.
ds=0
gp=0
case ",$format_tags," in *,DS,*) ds=1 ;; esac
case ",$format_tags," in *,GP,*) gp=1 ;; esac
if ((n_samples > 0 && ds + gp > 0)); then
    per_sample=""
    if ((ds)); then per_sample="$per_sample%DS\t"; fi
    if ((gp)); then per_sample="$per_sample%GP\t"; fi
    bcftools query -f "[$per_sample]\n" "$vcf" | awk -F'\t' -v k="$n_samples" -v ds="$ds" -v gp="$gp" '
        {
            for (j = 0; j < k; j++) {
                i = j * (ds + gp) + 1
                if (ds) {
                    if ($i !~ /^[.,]*$/) n_ds[j]++
                    i++
                }
                if (gp && $i !~ /^[.,]*$/) n_gp[j]++
            }
        }
        END { for (j = 0; j < k; j++) printf "%d\t%d\n", n_ds[j], n_gp[j] }' >"$counts"
else
    awk -v k="$n_samples" 'BEGIN { for (j = 0; j < k; j++) print "0\t0" }' >"$counts"
fi
paste "$names" "$counts" >"$samples"

if [[ -n "$fasta" ]]; then
    # norm's other messages go to the log. When norm cannot run (a contig the
    # FASTA lacks, an unreadable file), the check is recorded as check_failed
    # and the job goes on.
    n_records_ref_mismatch=$(
        { bcftools norm --check-ref w -f "$fasta" -Ou -o /dev/null "$vcf" 2>&1 || echo "NORM_FAILED"; } |
            awk '/^REF_MISMATCH\t/ { n++; next }
                /^NORM_FAILED$/ { failed = 1; next }
                { print > "/dev/stderr" }
                END { if (failed) print "failed"; else print n + 0 }'
    )
    ref_check_status=checked
    if [[ "$n_records_ref_mismatch" == failed ]]; then
        ref_check_status=check_failed
        n_records_ref_mismatch=""
    fi
else
    ref_check_status=no_reference
    n_records_ref_mismatch=""
fi

{
    printf 'n_records\t%s\n' "$n_records"
    printf 'n_samples\t%s\n' "$n_samples"
    printf 'site_axis_sha256\t%s\n' "$site_axis_sha256"
    printf 'panel_samples_sha256\t%s\n' "$panel_samples_sha256"
    printf 'panel_records_sha256\t%s\n' "$panel_records_sha256"
    printf 'bcftools_version\t%s\n' "$version"
    printf 'info_tags\t%s\n' "$info_tags"
    printf 'format_tags\t%s\n' "$format_tags"
    printf 'ref_check_status\t%s\n' "$ref_check_status"
    printf 'n_records_ref_mismatch\t%s\n' "$n_records_ref_mismatch"
} >"$summary"

echo "panel axis of $vcf: $n_records records, $n_samples sample column(s);" \
    "FORMAT tags '$format_tags'; REF check $ref_check_status" \
    "${n_records_ref_mismatch:+($n_records_ref_mismatch mismatch(es))}; bcftools $version"
