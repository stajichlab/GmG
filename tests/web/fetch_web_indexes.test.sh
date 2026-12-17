#!/bin/bash
# bash tests/web/fetch_web_indexes.test.sh : scripts/fetch_web_indexes.sh with a stub gh (no download).
# Cases: matching pins download and pass; a tampered download fails the SHA-256 check; a golden pin that differs from the web pin fails before any download.
set -uo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd)
S=$(mktemp -d); trap 'rm -rf "$S"' EXIT
mkdir -p "$S/bin" "$S/root/data/pages" "$S/root/data/golden" "$S/root/scripts"
cp "$here/scripts/fetch_web_indexes.sh" "$S/root/scripts/"
cat > "$S/bin/gh" <<'STUB'
#!/bin/bash
# stub: gh release download TAG --pattern F --dir D writes fixture bytes for F (CORRUPT=F writes other bytes)
tag=$3; shift 3; pat=""; dir=""
while [ $# -gt 0 ]; do case $1 in --pattern) pat=$2; shift 2;; --dir) dir=$2; shift 2;; *) shift;; esac; done
echo "$tag" >> "$GH_LOG"
content="fixture-$pat"; [ -n "${CORRUPT:-}" ] && [ "$pat" = "$CORRUPT" ] && content="tampered"
printf '%s' "$content" > "$dir/$pat"
STUB
chmod +x "$S/bin/gh"
h() { printf '%s' "$1" | shasum -a 256 | cut -d' ' -f1; }
reps=$(h fixture-bfd-reps-x.gmgi); full=$(h fixture-bfd-full.gmgi)
printf 'release: index-test\nbfd-reps-x.gmgi sha256 %s\nbfd-full.gmgi sha256 %s\n' "$reps" "$full" > "$S/root/data/pages/INDEX.txt"
pin_golden() { printf 'index: bfd-reps-x.gmgi (release index-test)\nsha256: %s\n' "$1" > "$S/root/data/golden/INDEX.txt"; }
run() { rm -rf "$S/out"; GH_LOG="$S/gh.log" PATH="$S/bin:$PATH" ROOT="$S/root" bash "$S/root/scripts/fetch_web_indexes.sh" "$S/out" >/dev/null 2>"$S/err"; }
fail=0
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1 (want $2, got $3)"; fail=1; fi; }

pin_golden "$reps"; : > "$S/gh.log"; run; rc=$?
check "matching pins: exit 0" 0 $rc
check "matching pins: both files downloaded" 2 "$(ls "$S/out" | wc -l | tr -d ' ')"

pin_golden "$reps"; CORRUPT=bfd-full.gmgi run; rc=$?
check "tampered download: exit 1" 1 $rc

pin_golden 0000; : > "$S/gh.log"; run; rc=$?
check "golden pin differs: exit 1" 1 $rc
check "golden pin differs: nothing downloaded" 0 "$(wc -l < "$S/gh.log" | tr -d ' ')"

exit $fail
