#!/bin/bash -l
#SBATCH -J gmg_clean_rebuild
#SBATCH -p stajichlab
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o logs/clean_rebuild_%j.log
# #223 (clean start): rebuilds the before index (the reference exclusions kept) and the after index (dropped, centroids
# reseeded as in 15_release_index.sbatch) from ONE current NCBI taxonomy and ONE set of sketches, plus the representatives
# index of #222. Use it when the taxonomy dump of a release is not on the HPCC: the before/after comparison then uses the
# same inputs on both sides. The numbers do not match a release exactly, because the taxonomy is newer.
#
# Inputs:  $SK   a folder of <id>.gsk sketches (k 21, scale 10000) for the release reference set (default $GR/sketch)
#          $REL  the release folder with MANIFEST.txt (default $GR/release/2026.10.5)
#          $W    the work folder (default ~/projects/GmG/bench/clean_rebuild_<date>; never the group folder)
# Needs the 72 excluded genomes and the decoys as sketches too: they are sketched here from BFD (EXCL) and the decoy download (DL).
# Output:  $W/index/before-s10000.gmgi, after-s10000.gmgi, after-reps-s20000.gmgi and $W/tax/ with the taxonomy md5.
set -euo pipefail
source "$(dirname "$0")/env.sh"
REPO=${GMG_REPO}
G=${G:-$REPO/target/release/gmg}
I=$GR/index
SK=${SK:-$GR/sketch}
REL=${REL:-$GR/release/2026.10.5}
DL=${DL:-$GR/decoys/dl}
C=${BFD_GENOMES}/clean
W=${W:-$HOME/projects/GmG/bench/clean_rebuild_$(date +%Y%m%d)}
W=$(cd "$(dirname "$W")" && pwd)/$(basename "$W")
mkdir -p $W/sk72 $W/sk_dec $W/sk_all $W/tax $W/index && cd $W

# 1. sketches: the 72 excluded fungi (from BFD) and the decoys (from their downloads); gmg names the files <id>.gsk
#    for the decoys (it strips .fna.gz) and <id>.purge.gsk for the BFD files, which are renamed below
EXCL=$(tr -d '\r' < $REPO/reports/label_audit/reference_exclusions.txt | grep .)
for id in $EXCL; do echo $C/$id.purge.fasta.gz; done > sk72.inputs
$G sketch -k 21 -s 10000 -q -o sk72 $(cat sk72.inputs)
for f in sk72/*.purge.gsk; do mv "$f" "${f%.purge.gsk}.gsk"; done
DEC=$(tail -n +2 $REPO/data/decoys/decoys.tsv | cut -f1 | grep .)
for id in $DEC; do echo $DL/$id.fna.gz; done > decoy.inputs
$G sketch -k 21 -s 10000 -q -o sk_dec $(cat decoy.inputs)
for f in $SK/*.gsk sk72/*.gsk sk_dec/*.gsk; do ln -sfn "$f" sk_all/; done
echo "sketches: $(ls sk_all | wc -l) (expect the release reference set plus 72 plus 80)"

# 2. taxonomy: current NCBI new_taxdump, md5 recorded in every index note
cd tax && curl -sfLO https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
MD5=$(md5sum new_taxdump.tar.gz | cut -d' ' -f1)
tar xzf new_taxdump.tar.gz nodes.dmp names.dmp merged.dmp delnodes.dmp && cd $W
LAB=$(popseq_labels $W); LABSHA=$(sha256sum $LAB | cut -c1-12)
TAXV="NCBI taxonomy new_taxdump md5 $MD5 ($(date +%Y%m%d)), fetched for the clean #223 build; BFD NCBI taxids, PopSeq curated species ($POPSEQ_REF, assembly_labels sha256 $LABSHA); original BFD species string kept as label"
NONFUNGAL=$(python3 -c "import json; print(','.join(json.loads([l.split('\t',1)[1] for l in open('$REL/MANIFEST.txt') if l.startswith('manifest.non_fungal_phyla')][0])))")

# 3. tables: fungi (all, then the exclusions dropped and centroids reseeded); decoys in both
python3 $REPO/scripts/normalize_taxonomy.py $I/meta.tsv tax meta_fungi_all.tsv --clusters $I/clusters_ani0.95.tsv --report taxonomy_normalization.md --taxdump-label "$TAXV" --curated $LAB
# Reference gate (#303): PopSeq-suppressed and atypical genomes are out of BOTH indexes (they are not part of the #223
# comparison); before = gated, after = gated minus the 72. The job stops here if PopSeq's table has no atypical flag.
reference_gate $W meta_fungi_all.tsv excluded_all.txt --manual $REPO/reports/label_audit/reference_exclusions.txt --out-auto excluded_auto.txt --report reference_gate.md \
  --out-marks gate_marks.tsv --out-rescue-candidates rescue_candidates.tsv
python3 $REPO/scripts/reseed_clusters.py meta_fungi_all.tsv meta_fungi_gated.tsv excluded_auto.txt $I/reps.order.txt
python3 $REPO/scripts/reseed_clusters.py meta_fungi_all.tsv meta_after.tsv.fungi excluded_all.txt $I/reps.order.txt
python3 $REPO/scripts/normalize_taxonomy.py $REPO/data/decoys/decoys.tsv tax meta_decoys.tsv --taxdump-label "$TAXV"
python3 - <<PY
rows = [l.rstrip("\n").split("\t") for l in open("meta_decoys.tsv")]
for r in rows[1:]:
    if not r[2]: r[2] = "Eukaryota (no phylum)"
open("meta_decoys.tsv", "w").write("".join("\t".join(r) + "\n" for r in rows))
PY
cat meta_fungi_gated.tsv meta_decoys.tsv | awk 'NR==1 || FNR>1' > meta_before.tsv
cat meta_after.tsv.fungi meta_decoys.tsv | awk 'NR==1 || FNR>1' > meta_after.tsv
python3 - <<PY
import csv
keep = {r["id"] for r in csv.DictReader(open("$I/reps.meta_reps1.tsv"), delimiter="\t")}
keep |= {r["id"] for r in csv.DictReader(open("meta_decoys.tsv"), delimiter="\t")}
rows = list(csv.reader(open("meta_after.tsv"), delimiter="\t"))
with open("meta_reps.tsv", "w") as o:
    o.write("\t".join(rows[0]) + "\n")
    for r in rows[1:]:
        if r[0] in keep: o.write("\t".join(r) + "\n")
PY
echo "rows: before $(tail -n +2 meta_before.tsv | wc -l), after $(tail -n +2 meta_after.tsv | wc -l), reps $(tail -n +2 meta_reps.tsv | wc -l)"

# 4. builds, then conversion to the packed format
NOTE="clean #223 build: taxonomy $MD5"
$G --threads 8 build --meta meta_before.tsv --sketches sk_all --scaled 10000 -o index/before_raw.gmgi --taxonomy-version "$TAXV" --non-fungal-phyla "$NONFUNGAL" --note "BEFORE exclusions: 72 kept; $NOTE"
$G convert index/before_raw.gmgi -o index/before-s10000.gmgi && rm -f index/before_raw.gmgi
$G --threads 8 build --meta meta_after.tsv --sketches sk_all --scaled 10000 -o index/after_raw.gmgi --taxonomy-version "$TAXV" --non-fungal-phyla "$NONFUNGAL" --note "AFTER exclusions: 72 dropped, centroids reseeded; $NOTE"
$G convert index/after_raw.gmgi -o index/after-s10000.gmgi && rm -f index/after_raw.gmgi
$G --threads 8 build --meta meta_reps.tsv --sketches sk_all --scaled 20000 -o index/reps_raw.gmgi --taxonomy-version "$TAXV" --non-fungal-phyla "$NONFUNGAL" --note "AFTER exclusions, representatives only; $NOTE"
$G convert index/reps_raw.gmgi -o index/after-reps-s20000.gmgi && rm -f index/reps_raw.gmgi
echo built
