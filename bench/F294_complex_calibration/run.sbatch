#!/bin/bash -l
#SBATCH -J f294_calib
#SBATCH -p highclock
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH -o logs/calib_%j.out
# F294: calibrate the species-complex call and the complex mixture check (#294). See README.md.
#
# Needs (environment):
#   GMG     the gmg binary built from the branch under test
#   OUT     output folder (sheet, runs, scores); the mixtures are written to $SCRATCH and removed with the job
#   TABLE   PopSeq catalog/labels/species_complexes.csv (scripts/fetch_species_complexes.sh)
#   INDEX   the reference index (clean rebuild of release 2026.10.5, s10000)
#   F1      bench F1 build folder (genome_results/labels.tsv, genomes/paths.txt)
#   CALIB   this folder's calib.py
#   SEED    seed of the mixture draw (default 1); MIXES_ONLY=1 skips runs A and B (for more draws in another folder)
set -euo pipefail
: "${GMG:?}" "${OUT:?}" "${TABLE:?}" "${INDEX:?}" "${F1:?}" "${CALIB:?}" "${SCRATCH:?}"
PY=/usr/bin/python3.12
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$OUT"
cd "$OUT"

$PY -I "$CALIB" sheet "$F1/genome_results/labels.tsv" "$F1/genomes/paths.txt" "$TABLE" sheet.tsv

common=(--index "$INDEX" --species-complexes "$TABLE" --no-report)
# A: each genome with its own genome hidden; B: with every genome of its NCBI species hidden
levels="self species"
[ "${MIXES_ONLY:-0}" = 1 ] && levels=""
for lvl in $levels; do
  [ -s "run_$lvl/results.jsonl" ] && [ "$(wc -l < "run_$lvl/results.jsonl")" -ge "$(($(wc -l < sheet.tsv) - 1))" ] && continue
  "$GMG" --threads "$T" -q run --sample-sheet sheet.tsv --exclude-level "$lvl" "${common[@]}" -o "run_$lvl" --resume
done

# C: in-silico mixtures
$PY -I "$CALIB" mixes sheet.tsv "$SCRATCH/mixes" --seed "${SEED:-1}"
cp "$SCRATCH/mixes/sheet.tsv" mix_sheet.tsv
cp "$SCRATCH/mixes/exclude.txt" mix_exclude.txt
"$GMG" --threads "$T" -q run --sample-sheet "$SCRATCH/mixes/sheet.tsv" --exclude-level self \
  --exclude-ids mix_exclude.txt "${common[@]}" -o run_mixes

{
  for lvl in $levels; do
    $PY -I "$CALIB" score "run_$lvl/results.jsonl" sheet.tsv
    echo
  done
  $PY -I "$CALIB" score run_mixes/results.jsonl sheet.tsv --mixes mix_sheet.tsv
} > scores.md
echo "done: $OUT/scores.md"
