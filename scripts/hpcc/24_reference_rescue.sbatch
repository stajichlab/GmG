#!/bin/bash -l
#SBATCH -J gmg_rescue
#SBATCH -p stajichlab
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 2:00:00
#SBATCH -o logs/reference_rescue_%j.out
# Rescue check of the reference gate (#303, owner decision 2027-01-01): classify each doubtful-identity genome that is the
# last of its species (reference_gate.py --out-rescue-candidates) with its own genome hidden, and write the verdicts
# (scripts/reference_rescue.py). The verdict table is committed as data/reference_gate_rescue.tsv.
#
# Needs (environment):
#   CAND    the gate's rescue candidates (id, species, genus, warnings)
#   INDEX   the reference index (e.g. the clean s10000 index of bench/K3_validation_222_223/clean/index/)
#   META    the metadata that index was built from (for the genus counts in the reasons)
#   OUT     output folder (~/projects/GmG/bench/<id>/); the run itself is written to $SCRATCH
# Optional: GENOMES (folder of <id>.fa.gz, default the BFD genomes), REPO (default $GMG_REPO). gmg is $GMG of env.sh.
set -euo pipefail
source $HOME/projects/GmG/scripts/hpcc/env.sh
: "${CAND:?}" "${INDEX:?}" "${META:?}" "${OUT:?}" "${SCRATCH:?}"
REPO=${REPO:-$GMG_REPO}
PY=/usr/bin/python3.12
T=${SLURM_CPUS_PER_TASK:-16}
export TMPDIR=$SCRATCH
mkdir -p "$OUT"; cd "$OUT"
$PY -I "$REPO/scripts/reference_rescue.py" sheet "$CAND" sheet.tsv ${GENOMES:+--genomes "$GENOMES"}
"$GMG" --version | tee gmg_version.txt
"$GMG" --threads "$T" -q run --sample-sheet sheet.tsv --exclude-level self --index "$INDEX" --no-report -o "$SCRATCH/rescue"
cp "$SCRATCH/rescue/results.tsv" "$SCRATCH/rescue/run.json" .
$PY -I "$REPO/scripts/reference_rescue.py" verdict "$CAND" results.tsv rescue.tsv --meta "$META"
echo "done: $OUT/rescue.tsv"
