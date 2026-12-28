#!/bin/bash -l
#SBATCH -J gmg_postfreeze
#SBATCH -p stajichlab
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 12:00:00
#SBATCH -o logs/postfreeze_%A_%a.log
#SBATCH --array=0-50%6
# #223 / #225: one post-freeze batch (25 NCBI assemblies, downloaded once) run against one index with one binary.
# Submit once per index, with the label and index set in the environment:
#   sbatch --export=ALL,WORK=$W,LABEL=clean-after,INDEX=$W/index/after-s10000.gmgi scripts/hpcc/21_postfreeze_batch.sbatch
# Results: $WORK/runs/$LABEL/postfreeze/bNNN/results.tsv. Needs $WORK/batches/ from `release_regression.sh prepare`.
set -euo pipefail
source "$(dirname "$0")/env.sh"
: "${WORK:?set WORK to the run folder}" "${LABEL:?set LABEL}" "${INDEX:?set INDEX}"
export THREADS=${THREADS:-8}
B=$(printf "%03d" "$SLURM_ARRAY_TASK_ID")
"$GMG_REPO/scripts/release_checks/release_regression.sh" batch "$WORK" "$B" "$LABEL=$GMG_REPO/target/release/gmg" "$INDEX"
