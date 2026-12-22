#!/bin/bash -l
#SBATCH -J gmg_release_regression
#SBATCH -p stajichlab
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 12:00:00
# #228: the fixed validation regression for a code release (scripts/release_checks/release_regression.sh).
#
# Three stages, submitted in order (the run folder WORK must be outside the shared group folder):
#   STAGE=sets     prepare the inputs, then truth and reads with PREV and CAND
#   STAGE=batch    one post-freeze batch: sbatch --array=0-50%6 with STAGE=batch (env as below)
#   STAGE=compare  merge and compare (run after the array, e.g. sbatch --dependency=afterok:<array id>)
#
# Required: WORK, PREV (gmg of the previous release), CAND (gmg of the candidate), INDEX (pinned index), PREV_LABEL, CAND_LABEL.
# Example (run from the HPCC checkout of the candidate, in ~/projects/GmG):
#   export WORK=$HOME/projects/GmG/bench/A228_release_regression
#   export PREV=/bigdata/stajichlab/shared/projects/GmG_runs/bin/gmg-ca8e3b9-20261030-234904 CAND=$PWD/target/release/gmg
#   export INDEX=/bigdata/stajichlab/shared/projects/GmG_runs/release/2026.10.5/bfd-2026.10.5-s10000.gmgi
#   export PREV_LABEL=v2026.10.5-ca8e3b9 CAND_LABEL=candidate
#   STAGE=sets sbatch --export=ALL scripts/release_checks/release_regression.sbatch
set -uo pipefail
REPO="${REPO:-$HOME/projects/GmG}"
export REPO THREADS="${SLURM_CPUS_PER_TASK:-8}"
: "${WORK:?set WORK}" "${PREV:?set PREV}" "${CAND:?set CAND}" "${INDEX:?set INDEX}" "${PREV_LABEL:?}" "${CAND_LABEL:?}"
R="$REPO/scripts/release_checks/release_regression.sh"
module load ncbi_datasets/18.30.1 2>/dev/null || true   # post-freeze batches only; the sets stage does not need it

case "${STAGE:?set STAGE=sets|batch|compare}" in
  sets)
    # prepare once: the post-freeze batch jobs read WORK/batches while the sets run
    [ -s "$WORK/sheets/truth.tsv" ] || "$R" prepare "$WORK" || exit 1
    "$R" set "$WORK" truth "$PREV_LABEL" "$PREV" "$INDEX" || exit 1
    "$R" set "$WORK" truth "$CAND_LABEL" "$CAND" "$INDEX" || exit 1
    "$R" set "$WORK" reads "$PREV_LABEL" "$PREV" "$INDEX" || exit 1
    "$R" set "$WORK" reads "$CAND_LABEL" "$CAND" "$INDEX" || exit 1
    ;;
  batch)
    B=$(printf "%03d" "${SLURM_ARRAY_TASK_ID:?run as an array}")
    "$R" batch "$WORK" "$B" "$PREV_LABEL=$PREV,$CAND_LABEL=$CAND" "$INDEX" ;;
  compare)
    "$R" compare "$WORK" "$PREV_LABEL" "$CAND_LABEL"
    rc=$?
    # exit 3 = a calibration rule fired (docs/recalibration.md): a result to read, not a failure of the run
    [ "$rc" = 3 ] && echo "TRIGGER: a calibration rule fired; read $WORK/compare.md"
    [ "$rc" = 0 ] || [ "$rc" = 3 ] || exit "$rc" ;;
  *) echo "unknown STAGE" >&2; exit 2 ;;
esac
