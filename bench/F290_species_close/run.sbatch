#!/bin/bash -l
#SBATCH -J f290_species_close
#SBATCH -p stajichlab
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 4:00:00
#SBATCH -o logs/species_close_%j.out
# F290: the gap between the top hit and the best hit of another species of the same complex, for the reference genomes
# of FSSC, RAC and FOSC with their own genome hidden (#290). See README.md.
#
# Needs (environment):
#   GMG      the gmg binary built from a branch with `qc.species_close` (schema 12 or later)
#   OUT      output folder (~/projects/GmG/bench/F290_species_close/<name>); the run itself is written to $SCRATCH
#   TABLE    PopSeq catalog/labels/species_complexes.csv with the RAC rows (scripts/fetch_species_complexes.sh)
#   INDEX    the reference index (s10000)
#   META     the metadata the index was built from (id, taxid, phylum..species), e.g. data/external/bfd_meta.tsv
#   CALIB    this folder's calib.py
# Optional:
#   GENOMES  folder of <id>.fa.gz (default: the BFD genomes); or PATHS, a file of genome paths
#   CURATED  PopSeq catalog/labels/assembly_labels.csv.gz (curated species); without it only the NCBI label is scored
#   CODES    complexes to take (default FSSC,RAC,FOSC)
set -euo pipefail
: "${GMG:?}" "${OUT:?}" "${TABLE:?}" "${INDEX:?}" "${META:?}" "${CALIB:?}" "${SCRATCH:?}"
GENOMES=${GENOMES:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes}
PY=/usr/bin/python3.12
T=${SLURM_CPUS_PER_TASK:-16}
export TMPDIR=$SCRATCH
mkdir -p "$OUT"
cd "$OUT"

src=(--genomes "$GENOMES")
[ -n "${PATHS:-}" ] && src=(--paths "$PATHS")
cur=()
[ -n "${CURATED:-}" ] && cur=(--curated "$CURATED")
$PY -I "$CALIB" sheet "$META" "$TABLE" sheet.tsv "${src[@]}" ${cur[@]+"${cur[@]}"} --codes "${CODES:-FSSC,RAC,FOSC}"

"$GMG" --version | tee gmg_version.txt
"$GMG" --threads "$T" -q run --sample-sheet sheet.tsv --exclude-level self --index "$INDEX" \
  --species-complexes "$TABLE" --no-report -o "$SCRATCH/run_self"
cp "$SCRATCH/run_self/results.jsonl" "$SCRATCH/run_self/results.tsv" "$SCRATCH/run_self/run.json" .

$PY -I "$CALIB" score results.jsonl sheet.tsv "$TABLE" --tsv gaps.tsv > scores.md
echo "done: $OUT/scores.md"
