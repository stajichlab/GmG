# scripts/

This folder holds only the scripts that build, release, test, deploy and serve GmG.
Investigations and validation studies are in `analysis/`:

* `analysis/gmg_validation/`: gmg benchmarks, truth sets, stress tests, reads, mixtures, long reads, tool comparison.
* `analysis/popgen_cocci/`, `analysis/popgen_sra/`: popsketch studies.

HPCC jobs read `scripts/hpcc/env.sh` (`$GR` = `/bigdata/stajichlab/shared/projects/GmG_runs`, `$GMG` = the deployed binary, `$GMG_REPO` = the checkout in `~/projects/GmG`).

## gmg: build and deploy the binary on the HPCC

| script | what |
|---|---|
| `hpcc/00_test.sbatch` | tests on a compute node after `git pull` |
| `hpcc/01_build_gmg.sbatch` | release build |
| `hpcc/deploy_gmg.sh` | install a versioned binary and swap the `bin/gmg` symlink (never overwrite a running binary) |
| `hpcc/env.sh` | shared environment of every HPCC job |

## gmg: build a reference index

Run in this order. Steps 1, 3 and 4 are light and run on the login node.

| step | script | output (under `$GR`) |
|---|---|---|
| 1 | `make_meta.py SAMPLES.csv GENOME_DIR $GR/index` | `index/meta.tsv`, `index/genomes.list` |
| 2 | split `genomes.list` into 120 chunks `index/chunks/chunk_000..119`, in file order (not scripted; the 2026.10 chunks fit `split -n l/120 -d -a 3`) | `index/chunks/` |
| 3 | `hpcc/02_sketch.sbatch` (`--array=0-119%50`) | `sketch/*.gsk` (k=21, scaled=1000) |
| 4 | `pick_reps.py $GR/index/meta.tsv BFD_TABLES_DIR $GR/index/reps` | `index/reps.order.txt`, `index/reps.meta_reps1.tsv` |
| 5 | `hpcc/03_index.sbatch` (only `bfd_s10000.gmgi` is needed by step 6) | `index/bfd_s*.gmgi` |
| 6 | `hpcc/08_cluster.sbatch` | `index/clusters_ani0.95.tsv` |
| 7 | `hpcc/17_decoys.sbatch` (the panel `data/decoys/decoys.tsv` was chosen once with `select_decoys.py`) | decoy sketches in `sketch/` |
| 8 | `hpcc/15_release_index.sbatch VER` (calls `normalize_taxonomy.py`, `reseed_clusters.py`, `make_index_release.sh`) | `release/VER/`: full and representatives indexes, `SHA256SUMS`, `MANIFEST.txt` |

Then publish: `gh release create index-VER <files> --latest=false` ([docs/index-distribution.md](../docs/index-distribution.md)).
Re-run `gmg cluster` (step 6) only when genomes are added ([docs/recalibration.md](../docs/recalibration.md)).

## gmg: check a release before use (`release_checks/`)

[docs/index-distribution.md](../docs/index-distribution.md) and [docs/recalibration.md](../docs/recalibration.md) say when to run these.

| script | what |
|---|---|
| `release_checks/25_release_stability.sbatch`, `26_release_stability_small.sbatch`, `release_compare.py` | old against new release with the same binary; exit code 3 = a recalibration rule fired |
| `release_checks/18_decoy_eval.sbatch VER` | non-fungal genomes against the new index |
| `release_checks/19_external_indigo.sbatch` | IndigoAg external assemblies |
| `release_checks/38_exclusion_check.sbatch OLD NEW` | releases that leave genomes out |
| `release_checks/wasm_golden.mjs` | wasm against native on the golden panel |
| `release_checks/04_bench.sbatch`, `analyze_bench.py`, `clade_calibration.py`, `margin_calibration.py`, `35_margin_calibration.sbatch` | recalibration, only when a rule fires |

## Used by CI, the web app and users

| script | used by |
|---|---|
| `golden_check.py`, `sourmash_parity.py` | `.github/workflows/golden.yml` |
| `build_site.sh` | `.github/workflows/pages.yml` (gmg and popsketch pages) |
| `popsketch_bundle.py` | popsketch: sketch bundles for the web page ([docs/popsketch.md](../docs/popsketch.md)) |
| `fetch_examples.sh` | [docs/tutorial.md](../docs/tutorial.md) |
| `wait_jobs.sh` | helper: wait for SLURM jobs |
