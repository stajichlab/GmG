# GmG: current design

This note says what the code does now. The original 2026-10-27 plan, with its tiers and estimates, is [docs/history/plan.md](docs/history/plan.md); it is history, not a plan. Results: [docs/limitations.md](docs/limitations.md) and [reports/validation/](reports/validation/). Dated history: [LOG.md](LOG.md).

## Goals

1. **Species guess** from sketches of assemblies or reads, from the command line (`gmg`) and in the browser (WebAssembly). Output is a call at each rank (phylum to species) plus an ANI cluster, each with a status (`ok`, `low_confidence` or `no_match`) and the hits behind it.
2. **Population sketches** (popsketch): a quick sketch-based audit and population structure (PCA, clusters, tree, report) for unassembled reads of a set of samples.

## How it works

- **Sketches.** FracMinHash with k = 21 and seed 42, compatible with sourmash 4.9.x. The release index uses scaled 10000. The sketch code is in `crates/gmg-core`; the sourmash agreement is checked in `crates/gmg-core/tests/oracle.rs`.
- **Index.** A `.gmgi` file of the reference genomes (format v3, packed). Built with `gmg build`, published per release (see [docs/index-distribution.md](docs/index-distribution.md)).
- **Calls.** `gmg guess` compares a query's sketch with the index. The containment ANI is `cq^(1/k)`, with `cq` the shared hashes over the query's hashes. Thresholds per rank are JSON files in `data/thresholds/`; the default is the `known` set (the `balanced` JSON is the same set without the `tentative_genus_min_ani` field). The rules are in `crates/gmg-core/src/call.rs`.
- **Pipelines.** `gmg run` (reads or assemblies to report), `gmg report`, `gmg validate` (against a truth table), `gmg bench` (leave-out benchmarks).
- **Population.** `popsketch run` sketches the samples, audits them (coverage, size, a second organism, label conflicts), then writes PCA, clusters, a tree and a report. See [docs/popsketch.md](docs/popsketch.md).
- **Browser.** The same Rust code as WebAssembly: `crates/gmg-wasm` (species guess) and `crates/popsketch-wasm` (popsketch), with the page in `web/`. See [docs/web.md](docs/web.md).

## Crates

| crate | role |
|---|---|
| `gmg-core` | sketching, index, search, calls, clustering helpers; no I/O |
| `gmg-input` | finding FASTA and FASTQ files, sample names, read pairs and lanes |
| `gmg-cli` | the `gmg` binary |
| `gmg-report`, `gmg-pdf` | the HTML report (no I/O) and the PDF |
| `gmg-wasm`, `popsketch-wasm` | browser builds |
| `gmg-py` | Python bindings (built with maturin; not a workspace member) |
| `popsketch` | population layer and `popsketch` binary |

## Open decisions

- Current state is kept in the release notes and [docs/README.md](docs/README.md); `STATUS.md` was deleted (it was stale).
- Whether the release-checklist lists every file that carries a version or an index name (see [docs/releasing.md](docs/releasing.md)).
