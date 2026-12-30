# F294: calibrating the species-complex call and the complex mixture check

Issue #294. Results and decisions: `reports/validation/complex_mixture.md`.

## What it measures

On the 2,111 BFD fusarioid genomes of bench F1, with the clean rebuild of index 2026.10.5 (s10000) and the PopSeq table
`catalog/labels/species_complexes.csv`:

| run | what is hidden from each query | question |
|---|---|---|
| A `run_self` | its own genome | does the complex call agree with FusariumID; how often does a clean genome get `complex_mixture_suspected` |
| B `run_species` | every genome of its NCBI species | the same, for a species missing from the reference |
| C `run_mixes` | the base genome; the contaminant genomes from every query | in-silico mixtures: is a second complex found |

Labels are FusariumID marker calls (`genome_results/labels.tsv`), trusted only within marker distance 0.01 over at least
4 loci. The mixtures add 100 kb pieces of a genome of another complex to a base genome until the contaminant is 2, 5, 10
or 20% of the bases: FOSC bases with FSSC, FFSC or FNSC; FSSC bases with FOSC; FGSC bases with FOSC or FSAMSC (8, 4 and
4 bases, one genome per FusariumID species, seed 1).

`calib.py score` recomputes the flag from `qc.complex_mixture` with the rule in `RULE` (kept equal to
`COMPLEX_MIXTURE_MIN_*` in `crates/gmg-core/src/classify.rs`), so a run made before a change of the rule can be scored
with the current one.

## Running it

```bash
# on the HPCC; GMG is a build of the branch under test
O=~/projects/GmG/bench/F294_complex_calibration/<name>; mkdir -p $O/logs
scripts/fetch_species_complexes.sh $O/species_complexes.csv --ref <PopSeq commit>
cd $O && sbatch --export=ALL,GMG=...,OUT=$O,TABLE=$O/species_complexes.csv,\
INDEX=.../clean/index/after-s10000.gmgi,F1=~/projects/GmG/bench/F1_fusariumid_build,\
CALIB=<repo>/bench/F294_complex_calibration/calib.py <repo>/bench/F294_complex_calibration/run.sbatch
```

About 20 minutes on 16 cores. The mixtures are written to `$SCRATCH` and removed with the job. `scores.md` holds the
three tables.

The floor itself is checked against all-pairs genome ANI by `scripts/release_checks/complex_ani_check.py`.
