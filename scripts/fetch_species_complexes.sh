#!/usr/bin/env bash
# Download the species-complex table that `gmg run` / `gmg guess --species-complexes` read.
#
# The table lives in PopSeq: catalog/labels/species_complexes.csv in https://github.com/stajichlab/PopSeq (columns and
# rules: PopSeq specifications/009-curated-species-labels.md, section "Species complexes"). FusariumID
# (https://www.fusarium.org/page/ID) is its authority for every complex except the F. graminearum species complex,
# which comes from a published list (Aoki et al. 2012). GmG does not embed a copy, so a run uses the table you choose
# and the run records which one.
#
# usage: scripts/fetch_species_complexes.sh OUT.csv [--ref REF]
#   OUT.csv  where to write the table
#   --ref    PopSeq branch, tag or commit to download (default main). Pin a commit for a reproducible run.
#
# Environment: GMG_POPSEQ_RAW overrides the base URL (default https://raw.githubusercontent.com/stajichlab/PopSeq);
# the tests point it at a local folder with file://.
set -euo pipefail

if [ $# -lt 1 ] || [ "${1#-}" != "$1" ]; then
  echo "usage: $0 OUT.csv [--ref REF]" >&2
  exit 2
fi
out="$1"
shift
ref=main
if [ "${1:-}" = "--ref" ]; then
  ref="${2:?--ref needs a branch, tag or commit}"
fi
base="${GMG_POPSEQ_RAW:-https://raw.githubusercontent.com/stajichlab/PopSeq}"
url="$base/$ref/catalog/labels/species_complexes.csv"

tmp="$(mktemp "${TMPDIR:-/tmp}/gmg_complexes.XXXXXX")"
trap 'rm -f "$tmp"' EXIT
if ! curl -fsSL "$url" -o "$tmp"; then
  echo "could not download $url" >&2
  exit 1
fi
head -1 "$tmp" | grep -q '^species,complex,complex_code,parent_code,collapse' || {
  echo "$url is not a species-complex table (unexpected header: $(head -1 "$tmp" | cut -c1-80))" >&2
  exit 1
}
n=$(($(wc -l < "$tmp") - 1))
[ "$n" -gt 0 ] || { echo "$url has no rows" >&2; exit 1; }
mv "$tmp" "$out"
trap - EXIT
sum=$( (command -v sha256sum >/dev/null && sha256sum "$out" || shasum -a 256 "$out") | cut -d' ' -f1)
echo "wrote $n species to $out from PopSeq $ref (sha256 $sum)" >&2
