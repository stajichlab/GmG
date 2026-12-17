#!/bin/bash
# usage: fetch_web_indexes.sh DEST
# Downloads the reference indexes pinned in data/pages/INDEX.txt from their GitHub release into DEST and checks each SHA-256.
# Fails when the representatives index in data/pages/INDEX.txt differs from the golden pin (data/golden/INDEX.txt), so the site
# only serves an index the golden panel has been run with. Version sort is not used: the release is named in the pin.
# ROOT overrides the repository root (for the test in tests/web/ or a dry run); gh must be logged in (GH_TOKEN in CI).
set -euo pipefail
dest=${1:?destination directory}
root=${ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
pin="$root/data/pages/INDEX.txt"
golden="$root/data/golden/INDEX.txt"
sha() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }

tag=$(awk '$1=="release:"{print $2; exit}' "$pin")
[ -n "$tag" ] || { echo "$pin: no release: line" >&2; exit 1; }
[ "$(awk '$2=="sha256"' "$pin" | wc -l | tr -d ' ')" -ge 1 ] || { echo "$pin: no index lines" >&2; exit 1; }

reps_name=$(awk '$2=="sha256" && $1 ~ /^bfd-reps-/ {print $1}' "$pin")
reps_sha=$(awk '$2=="sha256" && $1 ~ /^bfd-reps-/ {print $3}' "$pin")
[ "$(printf '%s\n' "$reps_name" | grep -c .)" -eq 1 ] || { echo "$pin: need exactly one bfd-reps- line" >&2; exit 1; }
gold_name=$(awk '$1=="index:"{print $2; exit}' "$golden")
gold_sha=$(awk '$1=="sha256:"{print $2; exit}' "$golden")
if [ "$gold_name" != "$reps_name" ] || [ "$gold_sha" != "$reps_sha" ]; then
  echo "golden pin ($gold_name $gold_sha) and web pin ($reps_name $reps_sha) differ: re-pin both to the same index" >&2
  exit 1
fi

mkdir -p "$dest"
awk '$2=="sha256"{print $1, $3}' "$pin" | while read -r f want; do
  gh release download "$tag" --pattern "$f" --dir "$dest" --clobber
  got=$(sha "$dest/$f" | awk '{print $1}')
  if [ "$got" != "$want" ]; then echo "$f: sha256 $got, pinned $want" >&2; exit 1; fi
  echo "ok $f ($tag)"
done
