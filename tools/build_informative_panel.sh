#!/usr/bin/env bash
# build_informative_panel.sh -- construct per-pool demultiplexing SNP panels.
#
# Reusable, project-agnostic tool. It lives with sc_pileup but is NOT part of the
# pileup workflow: it is called by (a) the workflow's optional panel rule for
# standalone use, and (b) orchestration DVC stages (e.g. a bcarc_chromium
# `build_informative_panels` stage). Pure: every project-specific input is an
# explicit argument; it reads no project config.
#
# Given a donor-genotype VCF (cohort or project), it emits, per capture, the SNP
# panel the demux pileup tallies at, applying up to three COMPOSABLE, optional
# steps -- all folded into one `bcftools view`:
#   [--common-sites REF]  restrict to a common-SNP backbone (harmonises WGS vs
#                         microarray-imputed donors onto identical sites). REF is
#                         a bgzipped+indexed VCF or a BED/tab sites file.
#   --donors  d1,d2,...   subset to the pool's donors (REQUIRED).
#   [--informative]       keep only sites polymorphic among those donors
#                         (`bcftools -c 1:minor`: drops all-hom-ref/all-hom-alt).
#                         The allele count is recomputed on the donor subset, so
#                         this is pool-specific.
#   [--fill-r2 VALUE]     give every site an INFO/R2, filling VALUE only where
#                         R2 is absent. popscle demuxlet with --geno-error-coeff
#                         reads per-site genotype error from R2 and ABORTS on the
#                         first site without one; typed/TYPED array sites carry
#                         ER2 rather than R2, and WGS/WTS-derived genotypes carry
#                         neither, so a merged multi-source panel always has
#                         gaps. Existing R2 values are never overwritten.
#                         VALUE=1 asserts "as good as directly observed", which
#                         is the right claim for typed and WGS sites. ER2 is NOT
#                         reused: it is a leave-one-out empirical R-square, a
#                         different quantity from the imputation R2 demuxlet
#                         models, and silently mixing the two would change the
#                         meaning of the field it reads.
#
# Purpose presets (set by the caller, not here):
#   demux    : --common-sites <backbone> --informative --fill-r2 1
#   Track B  : --common-sites <backbone>                 (germline hets, no info filter)
#   Track A  : (neither)                                 (somatic; keep every site)
#
#   --fill-r2 is only needed when demuxlet/freemuxlet may be run on the panel;
#   vireo and souporcell ignore INFO entirely.
#
# Modes:
#   single : --capture ID --donors LIST
#   batch  : --captures TSV   (lines: "<capture_id>\t<d1;d2;...>"; '#' comments ok)
# Output : <out-dir>/<capture_id>/informative.vcf.gz (+ .csi)
#
# Assumes the input VCF already carries proper donor GTs (source merge / harmonise
# and missing->0/0 are done upstream). Requires bcftools on PATH (run inside the
# demuxafy / bcftools container).

set -euo pipefail

vcf=""; out_dir=""; common=""; informative=0; fill_r2=""
captures_tsv=""; capture=""; donors=""

usage() { grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while [ $# -gt 0 ]; do
  case "$1" in
    --vcf)          vcf=$2; shift 2;;
    --out-dir)      out_dir=$2; shift 2;;
    --common-sites) common=$2; shift 2;;
    --informative)  informative=1; shift;;
    --fill-r2)      fill_r2=$2; shift 2;;
    --captures)     captures_tsv=$2; shift 2;;
    --capture)      capture=$2; shift 2;;
    --donors)       donors=$2; shift 2;;
    -h|--help)      usage 0;;
    *) echo "unknown arg: $1" >&2; usage 1;;
  esac
done

[ -n "$vcf" ] && [ -n "$out_dir" ] || { echo "need --vcf and --out-dir" >&2; usage 1; }

if [ -n "$fill_r2" ]; then
  case "$fill_r2" in
    ''|*[!0-9.]*|*.*.*) echo "--fill-r2 must be a number in [0,1], got: $fill_r2" >&2; exit 1;;
  esac
  awk -v v="$fill_r2" 'BEGIN{exit !(v+0 >= 0 && v+0 <= 1)}' \
    || { echo "--fill-r2 must be in [0,1], got: $fill_r2" >&2; exit 1; }
fi

build_one() {
  # $1=capture_id  $2=donors (',' or ';' separated)
  local cap=$1 dl=${2//;/,}
  local od="$out_dir/$cap"
  mkdir -p "$od"
  local args=(view -s "$dl" --force-samples)
  [ -n "$common" ]        && args+=(-T "$common")   # streaming site intersect
  [ "$informative" = 1 ]  && args+=(-c 1:minor)     # recomputed on the subset
  args+=("$vcf")
  if [ -n "$fill_r2" ]; then
    # Stream through awk: add the R2 header line if the source lacks one, then
    # append R2 to every INFO that has none. Existing values pass through
    # untouched, so a merged panel keeps each source's own R2 where it has one.
    # Counts go to stderr (the caller's log) so a silent all-sites fill -- which
    # would mean the upstream merge dropped R2 entirely -- is visible.
    bcftools "${args[@]}" -Ov \
      | awk -v r2="$fill_r2" -v cap="$cap" '
          BEGIN { FS = OFS = "\t" }
          /^##/ { if ($0 ~ /^##INFO=<ID=R2,/) seen = 1; print; next }
          /^#CHROM/ {
            if (!seen)
              print "##INFO=<ID=R2,Number=1,Type=Float,Description=\"Imputation accuracy (R-square); " r2 " filled where absent by build_informative_panel.sh\">"
            print; next
          }
          {
            n++
            if ($8 !~ /(^|;)R2=/) {
              $8 = ($8 == "." || $8 == "") ? "R2=" r2 : $8 ";R2=" r2
              f++
            }
            print
          }
          END { printf "  %s: filled R2 on %d of %d sites\n", cap, f+0, n+0 > "/dev/stderr" }' \
      | bgzip -c > "$od/informative.vcf.gz"
  else
    bcftools "${args[@]}" -Oz -o "$od/informative.vcf.gz"
  fi
  bcftools index -f "$od/informative.vcf.gz"
  echo "  $cap: $(bcftools view -H "$od/informative.vcf.gz" | wc -l) sites, donors=[$dl]"
}

if [ -n "$captures_tsv" ]; then
  echo "batch panel build from $captures_tsv -> $out_dir"
  while IFS=$'\t' read -r cap dl _; do
    [ -z "${cap:-}" ] && continue
    case "$cap" in \#*) continue;; esac
    build_one "$cap" "$dl"
  done < "$captures_tsv"
elif [ -n "$capture" ] && [ -n "$donors" ]; then
  build_one "$capture" "$donors"
else
  echo "need either --captures TSV or (--capture ID --donors LIST)" >&2; usage 1
fi
