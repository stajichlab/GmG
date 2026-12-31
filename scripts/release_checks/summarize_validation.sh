#!/usr/bin/env bash
# #222 / #223 / #225: merge the post-freeze batches and the bench shards, then write the three summaries
# (validation_summaries.py). Run after the post-freeze arrays (scripts/hpcc/21_postfreeze_batch.sbatch) and the bench
# shards (scripts/hpcc/22_bench_shard.sbatch) have finished.
#
#   WORK     run folder with runs/<label>/postfreeze/b*/results.tsv, bench/{reps,fullreflist}/bench_*.tsv and reps_ids.txt
#   BEFORE   label of the before index run (default clean-before), AFTER the after index run (default clean-after)
#   REL      release folder with meta_reps.tsv (default $GR/release/2026.10.5)
#   OUT      output folder (default $WORK/summaries)
#   TRUTH    post-freeze truth table (default data/validation/post_freeze.meta.tsv)
#   COMPLEXES  PopSeq species_complexes.csv: a species call of the same complex as the truth counts as right (#290); optional
# Needs pandas and numpy: set PY to a python that has them (default python3).
set -euo pipefail
source "$(dirname "$0")/../hpcc/env.sh" 2>/dev/null || true
REPO=$(cd "$(dirname "$0")/../.." && pwd)
WORK=${WORK:?set WORK}
BEFORE=${BEFORE:-clean-before}; AFTER=${AFTER:-clean-after}
REL=${REL:-$GR/release/2026.10.5}
OUT=${OUT:-$WORK/summaries}
PY=${PY:-python3}
TRUTH=${TRUTH:-$REPO/data/validation/post_freeze.meta.tsv}
S=$REPO/scripts/release_checks/validation_summaries.py
CX=(); [ -n "${COMPLEXES:-}" ] && CX=(--complexes "$COMPLEXES")
mkdir -p "$OUT"

for lab in "$BEFORE" "$AFTER"; do
  out=$OUT/postfreeze_$lab.results.tsv
  first=1
  for f in "$WORK"/runs/$lab/postfreeze/b*/results.tsv; do
    if [ $first -eq 1 ]; then cat "$f"; first=0; else tail -n +2 "$f"; fi
  done > "$out"
  echo "$lab rows: $(($(wc -l < "$out") - 1))"
done

# exclusion groups: 43 from the label audit (exclude_ids.txt), the other 29 of the 72 (reference_exclusions.txt)
comm -23 <(sort "$REPO/reports/label_audit/reference_exclusions.txt") <(sort "$REPO/reports/label_audit/exclude_ids.txt") > "$OUT/other29.txt"
awk '{print $1"\t43"}' "$REPO/reports/label_audit/exclude_ids.txt" > "$OUT/groups.tsv"
awk '{print $1"\t29"}' "$OUT/other29.txt" >> "$OUT/groups.tsv"

$PY "$S" reps-baseline --reps-ids "$WORK/reps_ids.txt" --decoys "$REPO/data/decoys/decoys.tsv" --meta-reps "$REL/meta_reps.tsv" \
  --reps-bench "$WORK/bench/reps" --baseline-bench "$WORK/bench/fullreflist" "$OUT/222_reps_vs_fullreflist.md"
$PY "$S" exclusion --before "$OUT/postfreeze_$BEFORE.results.tsv" --after "$OUT/postfreeze_$AFTER.results.tsv" --truth "$TRUTH" \
  --excluded "$REPO/reports/label_audit/reference_exclusions.txt" --groups "$OUT/groups.tsv" "${CX[@]}" "$OUT/223_exclusion.md"
$PY "$S" genus --results "$OUT/postfreeze_$AFTER.results.tsv" --truth "$TRUTH" "${CX[@]}" "$OUT/225_genus.md"
