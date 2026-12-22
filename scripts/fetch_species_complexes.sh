#!/usr/bin/env bash
# Build the species-complex table that `gmg run` / `gmg guess --species-complexes` read, from a FusariumID download.
#
# The table is derived from FusariumID (https://www.fusarium.org/page/ID) and is not shipped with gmg: FusariumID's
# terms apply to the copy you make, so you download the database yourself and keep the output on your machine.
#
# usage: scripts/fetch_species_complexes.sh SEQUENCES OUT.tsv [--collapse FOSC]
#   SEQUENCES  the FusariumID sequence download: the `sequencesindatabase<DATE>.zip` file, or the FASTA inside it
#   OUT.tsv    where to write the table (species, complex, collapse)
#
# Steps: unpack the zip (if given) into a new temporary folder, parse the FASTA into records
# (bench/F1_fusariumid/parse_fusariumid.py), then write the table (scripts/make_species_complexes.py). The temporary
# folder is removed at the end. FusariumID's data is untrusted input: it is only parsed, never executed.
set -euo pipefail

if [ $# -lt 2 ]; then
  echo "usage: $0 SEQUENCES OUT.tsv [--collapse FOSC]" >&2
  exit 2
fi
src="$1"
out="$2"
shift 2
collapse=FOSC
if [ "${1:-}" = "--collapse" ]; then
  collapse="${2:?--collapse needs a complex abbreviation}"
fi
# no empty-array expansion here: macOS /bin/bash (3.2) aborts on "${arr[@]}" under set -u

here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/.." && pwd)"
[ -f "$src" ] || { echo "no such file: $src" >&2; exit 1; }

work="$(mktemp -d "${TMPDIR:-/tmp}/gmg_fid.XXXXXX")"
trap 'rm -rf "$work"' EXIT

case "$src" in
  *.zip)
    mkdir "$work/unzipped"
    unzip -q "$src" -d "$work/unzipped"
    fasta="$(find "$work/unzipped" -name '*.fas' -o -name '*.fasta' | head -1)"
    [ -n "$fasta" ] || { echo "no .fas or .fasta file inside $src" >&2; exit 1; }
    ;;
  *) fasta="$src" ;;
esac

python3 -I "$repo/bench/F1_fusariumid/parse_fusariumid.py" "$fasta" "$work/parsed"
python3 -I "$repo/scripts/make_species_complexes.py" "$work/parsed/records.tsv" --collapse "$collapse" \
  --source "FusariumID (fusarium.org) download, $(basename "$src"); built by scripts/fetch_species_complexes.sh" > "$out"
[ -s "$out" ] || { echo "no table written to $out" >&2; exit 1; }
echo "wrote $(grep -cv '^#\|^species	' "$out") species to $out" >&2
