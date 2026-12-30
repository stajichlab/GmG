# Web app

## What leaves the browser

- **Never:** your sequence files, the sketches made from them, and the results.
- **Page visits and Classify presses:** counted by GoatCounter, account `hyphaltip` (decision: kept; no project account) (script self-hosted in `web/vendor/goatcounter-count.js`, ISC licence, unmodified). The count is one event per press, with nothing about the files. The page also reads the public count for the Classify button; counting can be blocked without affecting the analysis.
- **Accessions you type:** sent to NCBI (datasets API) only when you press *Fetch from NCBI*; run accessions for popsketch go to ENA only when you ask for them.
- **Examples:** the *Try an example* buttons download the example assemblies from NCBI.

`web/` is a static page that runs GmG in the browser: the same Rust code as the `gmg` command line, compiled to WebAssembly
(`crates/gmg-wasm`). Files are sketched on your computer and never uploaded. Results (records, `results.tsv`, `hits.tsv`
and the report) are identical to `gmg run` for the same inputs and index (floating-point values agree to the last digit or
two); `crates/gmg-wasm/tests/parity.mjs` checks this on 21 inputs (assemblies, mutants, reads, empty and invalid files) in CI.

* **Index:** pick a bundled index (the representatives index is published with the app) or any `.gmgi` file, for example the
  full index from the [index releases](https://github.com/stajichlab/GmG/releases). The index is cached in the browser
  (Cache API), so the next visit works offline.
* **Species complexes (optional):** the *F. oxysporum* species complex and other *Fusarium* complexes come from a table kept in PopSeq (`catalog/labels/species_complexes.csv`), which the page does not bundle. Download it with `scripts/fetch_species_complexes.sh` (or from the PopSeq repository) and choose it under *Options*; without it no complex is reported. The table stays in the page session, not in the cache.
* **Inputs:** drop files or a folder (`.fa .fna .fasta .fas .ffn .fsa .seq .dna .fq .fastq`, plain or `.gz`; gzip is decompressed in the
  browser). FASTQ: only the first N reads are read (default 500,000). The work runs in a Web Worker, with progress and Cancel.
* **Examples:** the *Try an example* buttons download a small public assembly (five fungi and one bacterium, `examples/examples.tsv`)
  straight from NCBI into the browser and queue it; nothing is stored in the repository or uploaded.
* **Outputs:** a sortable, filterable table; downloads of `results.tsv`, `hits.tsv` and `report.html`; "Print / save as PDF"
  opens the report in its own tab for the browser's print dialog.
* **Not in the browser:** merging R1/R2 and lane files into one sample (each file is a row), sample sheets, `--resume`.

## Build and run locally

```
pixi run wasm                                   # builds crates/gmg-wasm/pkg-web
scripts/build_site.sh _site bfd-reps-2026.10.5-s20000.gmgi
python3 -m http.server -d _site 8000            # the worker needs http(s); file:// does not work
```

## Publishing

`.github/workflows/pages.yml` builds the site on every push to `main` that touches the web app or the Rust code, bundles the
representatives index of the newest `index-*` release and deploys to GitHub Pages (repository setting: Pages source =
GitHub Actions) and the repository variable `PAGES_ENABLED=true`; until then the workflow only runs by hand. When the Pages build is enabled, the site bundles both indexes (the representatives index, 67 MB, and the full index, 213 MB). The full index can also be loaded from a file.

Memory: the browser holds the index once (about its file size plus the sketch of the current file): ~180 MB for the
representatives index, ~460 MB for the full index (`reports/performance_2026-10-28.md`).

Tested by hand in headless Chromium (load a bundled index, classify genomes and a FASTQ.gz, table, downloads, report, no console
errors). Firefox and Safari have not been tried; the page uses ES modules in a module worker, `DecompressionStream`, the
Cache API and `<input webkitdirectory>`, which current versions of all three support.
