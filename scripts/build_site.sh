#!/bin/bash
# usage: build_site.sh OUT_DIR [INDEX.gmgi ...]
# Assembles the static web app: web/*, the wasm package (pixi run wasm -> crates/gmg-wasm/pkg-web) and optional bundled indexes
# with index/manifest.json. Serve OUT_DIR with any static file server (the worker needs http(s), not file://).
set -euo pipefail
out=${1:?output directory}; shift || true
root=$(cd "$(dirname "$0")/.." && pwd)
rm -rf "$out"; mkdir -p "$out/pkg" "$out/pkg-ps" "$out/index" "$out/examples"
# every page, script and stylesheet in web/ and the vendored libraries: an explicit file list went stale when modules were added
# (the deployed pages then failed to import them: the worker did not start and nothing happened on Run);
# tests/web/site-files.test.mjs checks that everything the scripts import is in web/
cp "$root"/web/*.html "$root"/web/*.js "$root"/web/*.css "$out/"
cp -r "$root"/web/vendor "$out/vendor"
cp "$root"/examples/examples.tsv "$out/examples/"
# the simulated popsketch demo bundle is a release asset (examples-popsketch-demo), not in git: pages.yml downloads it and passes its path
if [ -n "${POPSKETCH_DEMO:-}" ]; then cp "$POPSKETCH_DEMO" "$out/examples/popsketch_demo_bundle.tar.gz"; fi
cp "$root"/crates/gmg-wasm/pkg-web/gmg_wasm.js "$root"/crates/gmg-wasm/pkg-web/gmg_wasm_bg.wasm "$out/pkg/"
cp "$root"/crates/popsketch-wasm/pkg-web/popsketch_wasm.js "$root"/crates/popsketch-wasm/pkg-web/popsketch_wasm_bg.wasm "$out/pkg-ps/"
python3 - "$out" "$@" <<'PY'
import json, os, re, shutil, sys
out, files = sys.argv[1], sys.argv[2:]
man = []
for f in files:
    name = os.path.basename(f)
    shutil.copy(f, os.path.join(out, "index", name))
    mb = round(os.path.getsize(f) / 1e6)
    title = "Representatives (fast, fewer species calls)" if "reps" in name else "Full reference"
    v = re.search(r"(\d{4})\.(\d{2})(?:\.(\d+))?", name)  # YYYY.MM[.N]: the monthly freeze and the build of it
    if v:
        title += f", {v[1]}.{v[2]}" + (f" build {v[3]}" if v[3] else "")
    man.append({"file": name, "title": title, "size_mb": mb, "bytes": os.path.getsize(f)})
json.dump(man, open(os.path.join(out, "index", "manifest.json"), "w"), indent=1)
print("site:", out, [m["file"] for m in man])
PY
