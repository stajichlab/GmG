#!/usr/bin/env bash
# #228: the fixed validation regression run for a code release. Runs the same three sets with the previous release's
# binary and with the release candidate, against the same pinned index, and writes what changed (release_compare.py).
#
#   truth      RefSeq truth set, leave-one-out (`--exclude-level self`): the genome's own copy is hidden from the reference
#              (652 minus the reference exclusions). Genomes are the BFD copies already on the HPCC.
#   reads      real Illumina reads, Coccidioides: R1 of 558 read sets, first 100,000 reads.
#   postfreeze NCBI fungal assemblies released after the BFD freeze, no quality filter (1,257; downloaded in batches of 25).
#
# Subcommands (WORK is the run folder; keep it out of the shared group folder, see docs/releasing.md):
#   prepare                         write WORK/sheets/ and WORK/batches/ from data/validation/ and the BFD folder
#   set SET LABEL BIN INDEX         run `truth` or `reads` with one binary: WORK/runs/LABEL/SET/results.tsv
#   batch B LABEL=BIN[,...] INDEX   download post-freeze batch B once, run each LABEL=BIN on it (WORK/runs/LABEL/postfreeze/bB)
#   compare PREV_LABEL CAND_LABEL   merge the shards and write WORK/compare.md (exit 3 when a calibration rule fires)
#
# Environment: REPO (checkout with data/ and scripts/; default: this file's repo), BFD (the BFD clean genome folder),
#              SHEET_EXCL (reference exclusions, default REPO/reports/label_audit/reference_exclusions.txt), THREADS.
set -uo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="${REPO:-$(cd "$HERE/../.." && pwd)}"
BFD="${BFD:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes/clean}"
COCCI_READS="${COCCI_READS:-/bigdata/stajichlab/shared/projects/Coccidioides/PopGenomics/2025_All_Cocci/Assembly/input}"
EXCL="${SHEET_EXCL:-$REPO/reports/label_audit/reference_exclusions.txt}"
THREADS="${THREADS:-8}"
BATCH_SIZE=25
VAL="$REPO/data/validation"

die() { echo "release_regression: $*" >&2; exit 1; }

cmd_prepare() {
  local W="$1"
  mkdir -p "$W/sheets" "$W/batches" "$W/runs"
  # truth: BFD-present RefSeq genomes whose BFD copy is in the index (exclusions are not in the index)
  awk -F'\t' -v bfd="$BFD" -v excl="$EXCL" '
    BEGIN { while ((getline l < excl) > 0) { gsub(/[ \r]/, "", l); if (l != "") ex[l] = 1 } ; print "id\tpath\tref" }
    NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
    $h["in_bfd"] != "no" && $h["in_bfd"] != "" && $h["bfd_id"] != "" && !($h["bfd_id"] in ex) {
      printf "%s\t%s/%s.purge.fasta.gz\t%s\n", $h["id"], bfd, $h["bfd_id"], $h["bfd_id"]
    }' "$VAL/truth_set.list.tsv" > "$W/sheets/truth.tsv"
  local n; n=$(($(wc -l < "$W/sheets/truth.tsv") - 1))
  [ "$n" -gt 0 ] || die "no truth rows (check $VAL/truth_set.list.tsv and $EXCL)"
  local missing=0
  while IFS=$'\t' read -r id path ref; do
    [ "$id" = id ] && continue
    [ -s "$path" ] || { echo "missing BFD genome for $id: $path" >&2; missing=$((missing + 1)); }
  done < "$W/sheets/truth.tsv"
  [ "$missing" -eq 0 ] || die "$missing truth genomes not found under $BFD (set BFD=)"
  echo "truth: $n genomes"
  # reads: the R1 list of the Coccidioides read sets (the farm is symlinks, as in analysis/gmg_validation/hpcc/11_cocci_reads.sbatch)
  mkdir -p "$W/reads_farm"
  while read -r p; do [ -n "$p" ] && ln -sf "$p" "$W/reads_farm/$(basename "$p")"; done < "$VAL/cocci_reads.r1.list"
  echo "reads: $(ls "$W/reads_farm" | wc -l) read sets"
  # post-freeze: accessions in batches of $BATCH_SIZE
  tail -n +2 "$VAL/post_freeze.meta.tsv" | cut -f1 | split -l "$BATCH_SIZE" -d -a 3 - "$W/batches/batch_"
  echo "post-freeze: $(ls "$W/batches" | wc -l) batches"
}

# gmg run of a folder or sample sheet with one binary; the output lands in WORK/runs/LABEL/SET
run_one() {  # BIN INDEX OUT [run args...]
  local bin="$1" index="$2" out="$3"; shift 3
  [ -x "$bin" ] || die "not an executable: $bin"
  rm -rf "$out"
  "$bin" --threads "$THREADS" -q run --index "$index" -o "$out" --no-report "$@"
}

cmd_set() {
  local W="$1" SET="$2" LABEL="$3" BIN="$4" INDEX="$5"
  local out="$W/runs/$LABEL/$SET"
  case "$SET" in
    truth) run_one "$BIN" "$INDEX" "$out" --sample-sheet "$W/sheets/truth.tsv" --exclude-level self ;;
    reads) run_one "$BIN" "$INDEX" "$out" "$W/reads_farm" --max-reads 100000 ;;
    *) die "set: truth or reads (post-freeze runs by batch)" ;;
  esac
  echo "$SET $LABEL: $(($(wc -l < "$out/results.tsv") - 1)) rows"
}

cmd_batch() {
  local W="$1" B="$2" PAIRS="$3" INDEX="$4"
  local list="$W/batches/batch_$B"
  [ -s "$list" ] || die "no batch $B"
  # download once into a temporary folder ($SCRATCH inside a job); both binaries read the same genomes
  local tmp; tmp="$(mktemp -d "${SCRATCH:-${TMPDIR:-/tmp}}/postfreeze_b$B.XXXXXX")"
  # expanded now: a local variable is gone when the EXIT trap runs, and set -u would then fail
  trap "rm -rf '$tmp'" EXIT
  local ok=0
  for try in 1 2 3 4; do
    if datasets download genome accession --inputfile "$list" --include genome --filename "$tmp/d.zip" --no-progressbar 2> "$tmp/dl.err"; then ok=1; break; fi
    sleep $((try * 30))
  done
  [ "$ok" = 1 ] || { cat "$tmp/dl.err" >&2; die "download failed for batch $B"; }
  mkdir "$tmp/x" "$tmp/genomes"
  unzip -oq "$tmp/d.zip" -d "$tmp/x"
  for f in "$tmp"/x/ncbi_dataset/data/GC*/*.fna; do
    [ -e "$f" ] && mv "$f" "$tmp/genomes/$(basename "$(dirname "$f")").fna"
  done
  echo "batch $B: $(ls "$tmp/genomes" | wc -l) of $(wc -l < "$list") genomes downloaded"
  local pair
  for pair in ${PAIRS//,/ }; do
    local label="${pair%%=*}" bin="${pair#*=}"
    run_one "$bin" "$INDEX" "$W/runs/$label/postfreeze/b$B" "$tmp/genomes"
  done
}

cmd_compare() {
  local W="$1" PREV="$2" CAND="$3"
  local merged="$W/merged"; mkdir -p "$merged"
  local label set
  for label in "$PREV" "$CAND"; do
    for set in truth reads postfreeze; do
      local d="$W/runs/$label/$set" f="$merged/$label.$set.tsv"
      if [ "$set" = postfreeze ]; then
        local shards=("$d"/b*/results.tsv)
        [ -s "${shards[0]}" ] || die "no post-freeze results for $label"
        head -1 "${shards[0]}" > "$f"
        for s in "${shards[@]}"; do tail -n +2 "$s" >> "$f"; done
      else
        [ -s "$d/results.tsv" ] || die "no $set results for $label"
        cp "$d/results.tsv" "$f"
      fi
    done
  done
  python3 "$HERE/release_compare.py" "$W/compare.md" --order "$PREV,$CAND" \
    --set "truth=$VAL/truth_set.list.tsv" --set "reads=$VAL/cocci_reads.truth.tsv" --set "postfreeze=$VAL/post_freeze.meta.tsv" \
    --excluded "$EXCL" \
    --results "$PREV:truth=$merged/$PREV.truth.tsv" --results "$CAND:truth=$merged/$CAND.truth.tsv" \
    --results "$PREV:reads=$merged/$PREV.reads.tsv" --results "$CAND:reads=$merged/$CAND.reads.tsv" \
    --results "$PREV:postfreeze=$merged/$PREV.postfreeze.tsv" --results "$CAND:postfreeze=$merged/$CAND.postfreeze.tsv"
}

case "${1:-}" in
  prepare) shift; cmd_prepare "${1:?WORK}" ;;
  set) shift; cmd_set "${1:?WORK}" "${2:?SET}" "${3:?LABEL}" "${4:?BIN}" "${5:?INDEX}" ;;
  batch) shift; cmd_batch "${1:?WORK}" "${2:?B}" "${3:?LABEL=BIN[,LABEL=BIN]}" "${4:?INDEX}" ;;
  compare) shift; cmd_compare "${1:?WORK}" "${2:?PREV_LABEL}" "${3:?CAND_LABEL}" ;;
  *) sed -n '2,20p' "$0" >&2; exit 2 ;;
esac
