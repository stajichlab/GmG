#!/bin/bash -l
#SBATCH -J gmg_bench
#SBATCH -p stajichlab
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH -o logs/bench_%A_%a.log
#SBATCH --array=0-11
# #222: one shard of `gmg bench` (leave-out, one mode) against one index, 12 shards merged afterwards.
# Set in the environment: MODE (loo, los or log), INDEX, SKETCHES, OUT_DIR, and optionally REFLIST (--ref-list file, for the
# full index restricted to the representatives). Output: $OUT_DIR/bench_$MODE.shard$SHARD.tsv. Existing shards are kept.
#   sbatch --export=ALL,MODE=loo,INDEX=$I,SKETCHES=$SK,OUT_DIR=$K/bench/reps scripts/hpcc/22_bench_shard.sbatch
# Note: a representatives index has no species with two genomes, so its los shards equal its loo shards (#222).
set -euo pipefail
source "$(dirname "$0")/env.sh"
: "${MODE:?set MODE}" "${INDEX:?set INDEX}" "${SKETCHES:?set SKETCHES}" "${OUT_DIR:?set OUT_DIR}"
SHARD=$SLURM_ARRAY_TASK_ID
mkdir -p "$OUT_DIR"
OUT="$OUT_DIR/bench_${MODE}.shard${SHARD}.tsv"
[ -s "$OUT" ] && exit 0
REF=()
[ -n "${REFLIST:-}" ] && REF=(--ref-list "$REFLIST")
"$GMG_REPO/target/release/gmg" --threads 4 -q bench --index "$INDEX" --sketches "$SKETCHES" "${REF[@]}" \
  --mode "$MODE" --seed 1 --shards 12 --shard-index "$SHARD" -o "$OUT"
