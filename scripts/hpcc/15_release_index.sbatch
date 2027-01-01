#!/bin/bash -l
#SBATCH -J gmg_release
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/GmG_runs/logs/15_release.%j.log
# Production indexes for a GitHub release (docs/index-distribution.md): full BFD s=10000 and the representatives-only s=20000,
# both with the ANI-cluster column and a manifest, in the compact v1 format.
set -euo pipefail
source $HOME/projects/GmG/scripts/hpcc/env.sh
VER=${VER:-2026.10.2}
R=$GR/release/$VER; mkdir -p $R; cd $R
I=$GR/index
# NCBI taxonomy: lineages and per-rank taxids come from the BFD NCBI taxids (scripts/normalize_taxonomy.py)
TD=$GR/taxdump_$(date +%Y%m%d)
if [ ! -s $TD/nodes.dmp ]; then
  mkdir -p $TD && cd $TD
  curl -sLO https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
  curl -sL https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz.md5 > md5.txt
  tar xzf new_taxdump.tar.gz nodes.dmp names.dmp merged.dmp delnodes.dmp
  cd $R
fi
MD5=$(md5sum $TD/new_taxdump.tar.gz 2>/dev/null | cut -d" " -f1); [ -n "$MD5" ] || MD5=$(cut -d" " -f1 $TD/md5.txt)
# PopSeq curated species override the BFD taxid of a genome (PopSeq spec 009; issue #294, PopSeq #66)
LAB=$(popseq_labels $R); LABSHA=$(sha256sum $LAB | cut -c1-12)
TAXV="NCBI taxonomy new_taxdump md5 $MD5 ($(basename $TD | sed s/taxdump_//)); BFD NCBI taxids, PopSeq curated species ($POPSEQ_REF, assembly_labels sha256 $LABSHA); original BFD species string kept as label"
python3 $GMG_REPO/scripts/normalize_taxonomy.py $I/meta.tsv $TD meta_full.tsv --clusters $I/clusters_ani0.95.tsv \
  --report taxonomy_normalization.md --taxdump-label "new_taxdump md5 $MD5" --curated $LAB
# genomes with ambiguous labels are not in the reference (reports/label_audit/reference_exclusions.txt: the 43 of the label audit and 14
# more found by the truth-set run, #39 = 57 from 2026.10.3, plus 15 tier A/B genomes of the hand-off report, #14, from 2026.10.5): drop them from the metadata table before anything is built (their sketches stay in the store)
# A removed genome can be a cluster centroid (15 of the first 57 were): reseed_clusters.py gives such a cluster a new centroid (the first remaining
# member in the BFD priority order) so that `cluster` never names a genome that is not in the index (#47, reports/validation/clusters_vs_skani.md).
# Reference gate (#303): also drop what PopSeq suppresses (untrusted sources) and what NCBI marks atypical with a warning the policy
# drops (data/reference_gate_policy.tsv: identity warnings always, assembly warnings unless the last genome of a species)
# and the rescue verdicts (data/reference_gate_rescue.tsv). Marked genomes: gate_marks.tsv; new rescue candidates (a
# species newly left with only identity-warning genomes): rescue_candidates.tsv, for scripts/hpcc/24_reference_rescue.sbatch. The job stops here if PopSeq's table has no atypical flag. Report: reference_gate.md.
reference_gate $R meta_full.tsv excluded.txt --manual $GMG_REPO/reports/label_audit/reference_exclusions.txt --report reference_gate.md \
  --out-marks gate_marks.tsv --out-rescue-candidates rescue_candidates.tsv
python3 $GMG_REPO/scripts/reseed_clusters.py meta_full.tsv meta_full.excl.tsv excluded.txt $I/reps.order.txt && mv meta_full.excl.tsv meta_full.tsv
# non-fungal decoys (#79): data/decoys/decoys.tsv, sketched by 17_decoys.sbatch; same normalization, appended to the table
python3 $GMG_REPO/scripts/normalize_taxonomy.py $GMG_REPO/data/decoys/decoys.tsv $TD meta_decoys.tsv --taxdump-label "new_taxdump md5 $MD5"
# decoys whose lineage has no phylum rank (Opisthokonta/SAR/etc. protists) get a placeholder so the not_fungal flag can match them
python3 - <<PY
rows = [l.rstrip("\n").split("\t") for l in open("meta_decoys.tsv")]
for r in rows[1:]:
    if not r[2]: r[2] = "Eukaryota (no phylum)"
open("meta_decoys.tsv", "w").write("".join("\t".join(r) + "\n" for r in rows))
PY
tail -n +2 meta_decoys.tsv >> meta_full.tsv
NDECOY=$(tail -n +2 meta_decoys.tsv | wc -l)
NEXCL=$(grep -c . excluded.txt)
NONFUNGAL=$(cut -f3 meta_decoys.tsv | tail -n +2 | sort -u | paste -sd, -)
echo "non-fungal phyla: $NONFUNGAL"
# representatives: the same normalized rows, restricted to the representative ids (all decoys are kept)
python3 - <<PY
import csv
keep = {r["id"] for r in csv.DictReader(open("$I/reps.meta_reps1.tsv"), delimiter="\t")}
keep |= {r["id"] for r in csv.DictReader(open("meta_decoys.tsv"), delimiter="\t")}
rows = list(csv.reader(open("meta_full.tsv"), delimiter="\t"))
with open("meta_reps.tsv", "w") as o:
    o.write("\t".join(rows[0]) + "\n")
    for r in rows[1:]:
        if r[0] in keep: o.write("\t".join(r) + "\n")
PY
$GMG --threads 8 build --meta meta_full.tsv --sketches $GR/sketch --scaled 10000 -o full_raw.gmgi \
  --taxonomy-version "$TAXV" --non-fungal-phyla "$NONFUNGAL" \
  --note "full reference; ANI clusters at 0.95; excludes $NEXCL genomes (reference gate, #303: ambiguous labels in reports/label_audit/reference_exclusions.txt, PopSeq-suppressed sources, NCBI atypical per data/reference_gate_policy.tsv; PopSeq $POPSEQ_REF); plus $NDECOY non-fungal decoy genomes (data/decoys/decoys.tsv)"
$GMG convert full_raw.gmgi -o bfd-$VER-s10000.gmgi
$GMG --threads 8 build --meta meta_reps.tsv --sketches $GR/sketch --scaled 20000 -o reps_raw.gmgi \
  --taxonomy-version "$TAXV" --non-fungal-phyla "$NONFUNGAL" \
  --note "representatives only (best genome per species, BFD rule); ANI clusters at 0.95 where the centroid is in the full index; plus $NDECOY non-fungal decoy genomes"
$GMG convert reps_raw.gmgi -o bfd-reps-$VER-s20000.gmgi
rm -f full_raw.gmgi reps_raw.gmgi
bash $GMG_REPO/scripts/make_index_release.sh bfd-$VER-s10000.gmgi bfd-reps-$VER-s20000.gmgi
ls -la $R
