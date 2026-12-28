# Reference indexes: provenance and distribution

An index (`.gmgi`) carries a one-line JSON **manifest** written by `gmg build` (`gmg info INDEX` prints it as `manifest.*`; `gmg run` copies it into `run.json` under `index.manifest`):

| key | meaning |
|---|---|
| `gmg`, `commit` | tool version and git commit that built it |
| `built_utc` | build time |
| `format` | `GMGIDX01` (raw), `GMGIDX02` (compact v1) or `GMGIDX03` (packed v3, the default of `gmg convert`: loads in ~0.1 s and stays near the file size in memory; `--format v1` writes the older one); `converted_utc` is added by convert |
| `k`, `scaled`, `seed` | sketch parameters; queries with a different k or seed are refused, a coarser query `scaled` is refused, a finer one is downsampled |
| `genomes`, `skipped` | genomes indexed, and metadata rows without a usable sketch |
| `meta_sha256`, `meta_name` | checksum and name of the metadata table the index was built from |
| `taxonomy_version`, `note` | set with `gmg build --taxonomy-version "NCBI 2026-10" --note "..."` |

Indexes built before manifests existed print `manifest (none ...)`; rebuild (`gmg build`, minutes on the HPCC) to get one.

## Releases (GitHub release assets)

Indexes are data, released separately from code (`v*` tags are code): one GitHub release per index version, tag `index-YYYY.MM` (a later build of the same monthly freeze adds `.N`, e.g. `index-2026.10.5` is the fifth build of the 2026.10 freeze), not marked as the latest release. First release: [index-2026.10](https://github.com/stajichlab/GmG/releases/tag/index-2026.10). Assets:

* `bfd-YYYY.MM-s10000.gmgi`: full reference, ~200 MB (23.7k genomes, ANI clusters at 0.95 in the `cluster` column);
* `bfd-reps-YYYY.MM-s20000.gmgi`: representatives only (best genome per species), for browsers and laptops, ~60 MB; fewer species calls (see the release notes) checked against the full index with the same references: no drop of more than 1 point in precision at phylum to genus (`reports/validation/post_freeze_checks_2026-12/`);
* `SHA256SUMS` and `MANIFEST.json` (the `gmg info` output of each file).

`scripts/make_index_release.sh INDEX...` writes `SHA256SUMS` and `MANIFEST.txt` next to the files. Release assets are limited to 2 GB each, which these indexes are far below.

Building a release: `scripts/hpcc/15_release_index.sbatch` (HPCC) writes the two indexes, `SHA256SUMS` and `MANIFEST.txt`; `gh release create index-YYYY.MM <files> --latest=false` publishes them.

## Licence and attribution

The index files are CC0 (see [LICENSE-DATA.md](../LICENSE-DATA.md)). They hold sketches and labels, not sequence, but each genome is recorded by its assembly accession (and version) in the index and in the manifest's `meta_name` table. The sequences and metadata keep the terms of their sources (NCBI and the submitters): cite the accessions you use, and the release tag for the index. Genomes that are not public yet are not in a release: a release lists only the genomes its build used (`skipped` in the manifest counts metadata rows without a usable sketch).

## Current reference

The current reference is **[index-2026.10.5](https://github.com/stajichlab/GmG/releases/tag/index-2026.10.5)**: full index 23,677 genomes (23,669 fungi - 72 ambiguous-label genomes + 80 non-fungal decoys), representatives index 7,479 genomes.
It supersedes 2026.10.4 (full 23,692; the 15 tier A/B genomes of `reports/label_audit/upstream_report.md` are now left out as well, maintainer decision 2026-10-30; tier C and the assembly GCA_982397225.1 stay in).
Earlier releases stay available for reproducing old results. Pinned to the representatives index of 2026.10.5: the golden panel (`data/golden/INDEX.txt`), the examples (`examples/README.md`), and the web app, whose workflow
(`.github/workflows/pages.yml`) bundles the representatives index of the newest `index-*` release when it is run. Check a new release before it becomes the web app's index: `scripts/release_checks/18_decoy_eval.sbatch VER`, `19_external_indigo.sbatch` (`INDEX=`),
`38_exclusion_check.sbatch OLD NEW` (for releases that leave genomes out), the golden panel and a wasm-versus-native check on the representatives index.


## Hosting limits (GitHub)

| where | limit | note |
|---|---|---|
| release asset | 2 GB per file | index releases; a browser cannot fetch them cross-origin (the download redirect sends no CORS header), so the web app cannot load an index from a release |
| git repository | 100 MB per committed file | never commit an index |
| GitHub Pages site | 1 GB in total, 10 minute deploy | no documented per-file limit for an Actions-built artifact: the 213 MB full index is served from gmg.fungalgenomes.org (checked 2026-10-31); the site holds the representatives and the full index of the newest release, about 280 MB |
