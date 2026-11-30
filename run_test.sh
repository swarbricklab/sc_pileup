#! /bin/bash
# Run the sc_pileup pileup on the bundled PUBLIC test fixture (all three engines),
# locally with singularity, and (with --check) verify it against the DVC-tracked
# golden.
#
# Assumes:
#   * conda env `snakemake_7.32.4`
#   * the fixtures + golden are materialised:  dvc pull   (or dvc checkout)
#   * the two singularity images + genome FASTA exist at the paths in
#     .tests/integration/config.yaml (NCI-resident; see that file's header)
#
# Usage:
#   ./run_test.sh              # run all three engines into results/test
#   ./run_test.sh --check      # run, then content-compare results/test to .tests/integration/golden
#                              # and check the QC tables against the column dictionary
#   ./run_test.sh -n           # dry run
#   CORES=8 ./run_test.sh      # more local cores
set -euo pipefail

# Make conda usable on a bare (non-login) compute shell, e.g. under `qxub exec`
# in CI: the binary may be on PATH but its shell functions are not set up, so
# `conda activate` errors with "Run 'conda init'". Source the profile if conda is
# absent, then always install the shell hook before activating. Override
# CONDA_PROFILE if your install lives elsewhere.
if ! command -v conda >/dev/null 2>&1; then
    source "${CONDA_PROFILE:-/g/data/a56/conda/miniconda/etc/profile.d/conda.sh}"
fi
eval "$(conda shell.bash hook)"
conda activate snakemake_7.32.4

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module load singularity 2>/dev/null || true

# Pull --check out of the args passed through to snakemake.
check=false
sm_args=()
for a in "$@"; do
    if [[ "$a" == "--check" ]]; then check=true; else sm_args+=("$a"); fi
done

snakemake \
    --snakefile "$HERE/workflow/Snakefile" \
    --configfile "$HERE/.tests/integration/config.yaml" \
    --workflow-profile "$HERE/profiles/workflow" \
    --use-singularity \
    --singularity-args "--bind /g/data/a56,/scratch/a56" \
    --singularity-prefix "${SINGULARITY_PREFIX:-/g/data/a56/software/singularity/images}" \
    --cores "${CORES:-4}" \
    ${sm_args[@]+"${sm_args[@]}"}

if [[ "$check" == true ]]; then
    echo "=== comparing results/test to the golden (.tests/integration/golden) ==="
    status=0
    python3 "$HERE/.tests/integration/compare_golden.py" "$HERE/.tests/integration/golden" "$HERE/results/test" || status=$?
    # The QC tables against the column dictionary (workflow/schemas/qc_columns.tsv),
    # in the folder the fixture config gives them. The check fails when the
    # dictionary lists tables and none is there.
    qc_dir=$(python3 -c 'import os, sys, yaml
outs = yaml.safe_load(open(sys.argv[2]))["outs"]
print(os.path.join(sys.argv[1], outs.get("qc", os.path.join(outs["root"], "qc"))))' "$HERE" "$HERE/.tests/integration/config.yaml")
    echo "=== checking the QC tables under $qc_dir ==="
    python3 "$HERE/.tests/unit/check_qc_tables.py" "$qc_dir" || status=$?
    exit "$status"
fi
