#!/usr/bin/env bash
#SBATCH -p stajichlab -c 2 --mem 8G -t 1:00:00 -J pf_truth -o logs/pf_truth.%j.log
# #290: rebuild the post-freeze truth table for the same 1,257 genomes (relabel_post_freeze.py), then rescore the
# existing post-freeze runs against it (summarize_validation.sh). GmG's calls are not rerun; only the truth changes.
#
#   TAXDUMP  folder with new_taxdump.tar.gz (default: the clean #223 rebuild's, so truth and index share one taxonomy)
#   WORK     run folder of the post-freeze and bench runs (summarize_validation.sh); empty = rebuild the table only
#   OUTDIR   where the new table, its report and the new summaries go (default $GMG_REPO/bench/F290_truth_rebuild)
#   REFMETA  reference metadata for species_in_bfd / genus_in_bfd (default: the clean rebuild's after index,
#            meta_after.tsv.fungi beside TAXDUMP, i.e. the index the runs were scored on)
#   PY       a python with pandas and numpy (summaries); relabel_post_freeze.py needs only the standard library
# PopSeq files come from PopSeq $POPSEQ_REF (default main): catalog/kingdom/fungi_assemblies.csv.gz and
# catalog/labels/assembly_labels.csv.gz (or POPSEQ_LABELS).
set -euo pipefail
source "${GMG_REPO:-$HOME/projects/GmG}/scripts/hpcc/env.sh"
REPO=${REPO:-$GMG_REPO}
TAXDUMP=${TAXDUMP:-$HOME/projects/GmG/bench/K3_validation_222_223/clean/tax}
OUTDIR=${OUTDIR:-$HOME/projects/GmG/bench/F290_truth_rebuild}
WORK=${WORK:-}
PY=${PY:-python3}
REFMETA=${REFMETA:-$(dirname "$TAXDUMP")/meta_after.tsv.fungi}
T=${SCRATCH:-$(mktemp -d)}/pf_truth
mkdir -p "$T" "$OUTDIR"

tar xzf "$TAXDUMP/new_taxdump.tar.gz" -C "$T" rankedlineage.dmp nodes.dmp
MD5=$(md5sum "$TAXDUMP/new_taxdump.tar.gz" | cut -d' ' -f1)
curl -sfL -o "$T/fungi_assemblies.csv.gz" \
  "https://raw.githubusercontent.com/stajichlab/PopSeq/$POPSEQ_REF/catalog/kingdom/fungi_assemblies.csv.gz"
LAB=$(popseq_labels "$T")
SUPP=$T/suppressed_assemblies.csv.gz; CXF=$T/species_complexes.csv
curl -sfL -o "$SUPP" "https://raw.githubusercontent.com/stajichlab/PopSeq/$POPSEQ_REF/catalog/labels/suppressed_assemblies.csv.gz"
curl -sfL -o "$CXF" "https://raw.githubusercontent.com/stajichlab/PopSeq/$POPSEQ_REF/catalog/labels/species_complexes.csv"
POPSEQ_SHA=$(git ls-remote https://github.com/stajichlab/PopSeq.git "$POPSEQ_REF" | cut -f1 | head -1)

python3 "$REPO/analysis/gmg_validation/relabel_post_freeze.py" "$REPO/data/validation/post_freeze.meta.tsv" \
  "$T/fungi_assemblies.csv.gz" "$T" "$REFMETA" "$OUTDIR/post_freeze.meta.tsv" \
  --curated "$LAB" --suppressed "$SUPP" --report "$OUTDIR/relabel_report.md"
printf '\nTaxdump new_taxdump.tar.gz md5 %s; PopSeq %s (%s); reference metadata %s.\n' "$MD5" "$POPSEQ_REF" "$POPSEQ_SHA" "$REFMETA" >> "$OUTDIR/relabel_report.md"

if [ -n "$WORK" ]; then
  WORK=$WORK TRUTH=$OUTDIR/post_freeze.meta.tsv OUT=$OUTDIR/summaries PY=$PY COMPLEXES=$CXF \
    bash "$REPO/scripts/release_checks/summarize_validation.sh"
fi
