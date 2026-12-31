# F290: choosing the margin of `species_close_in_complex`

Issue #290 (owner decision 2026-12-31). *Fusarium solani* and *F. falciforme* (FSSC), and *Rhizopus delemar* and
*R. arrhizus* (RAC), are hard to tell apart from a genome sketch. The species call stays; the flag
`species_close_in_complex` marks a call when the best hit of another species of the same complex is within
`SPECIES_CLOSE_MARGIN` ANI of the top hit (`crates/gmg-core/src/call.rs`). The margin is **0.01**, measured here
and kept by the owner (2026-12-31, #290). Result: `scores_run1.md`.

## Result (run1, 2026-12-31)

HPCC job 34006712 (gmg 8d8f886, clean after-s10000 index, PopSeq species_complexes.csv at bc8b587 with RAC), 1,003
genomes, 4 minutes: 154 species calls, 742 collapsed to FOSC, 103 withheld.

| complex | species calls | flagged at 0.01 | right, flagged | wrong in the complex, flagged |
|---|---|---|---|---|
| RAC | 63 | 55 | 53 of 60 | 2 of 3 |
| FOSC (*F. oxysporum*, complex not resolved so not collapsed) | 51 | 48 | 48 of 50 | 0 of 1 |
| FSSC | 38+ | 0 | 0 (closest right call 0.015) | none among calls |

*R. arrhizus* and *R. delemar* are within 0.01 in 62 of 70 genomes even when the call is right, so the flag means "this
pair is hard to tell apart" rather than "this call is wrong". FSSC withholds its risky cases (21 genomes whose vote was
another FSSC species). The two wrong calls not flagged are 0.019 and 0.05 away; 0.0025 would catch the same two errors
and flag 21 right calls. Only 4 wrong same-complex species calls in all, so the margin is not tightly chosen.

## What it measures

Every reference genome whose NCBI or curated species is in FSSC, RAC or FOSC is classified with its own genome hidden
(`--exclude-level self`). `qc.species_close.ani_gap` is the ANI of the top hit minus the ANI of the best hit of another
species of the same complex. `scores.md` gives its distribution (minimum, 5%, median, 95%, maximum, and the number of
genomes at or under 0.0025, 0.005, 0.01, 0.015 and 0.02) by complex, by label (NCBI: the index metadata; curated: PopSeq
`catalog/labels/assembly_labels.csv.gz`) and by whether the species gmg names is that label (`right`,
`wrong, same complex`, `wrong, other`). `gaps.tsv` has one row per genome.

How to read it: a good margin flags most `wrong, same complex` names and few `right` ones. If the two distributions
overlap fully, no margin separates them and the flag says only "another species of the complex is near".

- FOSC collapses, so its species is never called and never flagged; it is here as the reference case of a complex
  whose species are known not to be separable (the first table counts it by the species vote).
- A species vote needs 0.9 agreement among the hits with at least 0.9 of the top hit's shared hashes
  (`Thresholds::margin`, about 0.005 ANI). A second species inside that band usually withholds the species
  (`low_agreement`), so most flagged calls will have a gap between 0.005 and the margin, or a second species that is
  outvoted.
- The existing F294 outputs cannot answer this: their `results.jsonl` files were not kept (only `scores.md`), and RAC
  genomes were not in that set. `F1_fusariumid_build/ani_s1000.tsv` (all-pairs genome ANI of the fusarioid genomes) can
  cross-check the *Fusarium* gaps, but it does not hold the species gmg names.

## Running it

```bash
# on the HPCC; GMG is a build of a branch with qc.species_close (schema 12)
O=~/projects/GmG/bench/F290_species_close/<name>; mkdir -p $O/logs
R=~/projects/GmG            # the checkout with this folder
scripts/fetch_species_complexes.sh $O/species_complexes.csv --ref <PopSeq commit with the RAC rows, PopSeq#71>
curl -sfL -o $O/assembly_labels.csv.gz \
  https://raw.githubusercontent.com/stajichlab/PopSeq/<commit>/catalog/labels/assembly_labels.csv.gz
cd $O && sbatch --export=ALL,GMG=$R/target/release/gmg,OUT=$O,TABLE=$O/species_complexes.csv,\
INDEX=<.../index/after-s10000.gmgi>,META=<the meta.tsv that index was built from>,\
CURATED=$O/assembly_labels.csv.gz,CALIB=$R/bench/F290_species_close/calib.py $R/bench/F290_species_close/run.sbatch
```

About 1,000 genomes (FOSC about 800, RAC about 80, FSSC about 50 in BFD), so roughly 20 minutes on 16 cores; this time
is an estimate from bench F294, not measured. The run folder is written to `$SCRATCH`; `results.jsonl`, `results.tsv`,
`run.json`, `sheet.tsv`, `gaps.tsv` and `scores.md` are kept in `$O`.

`META` must be the metadata the index was built from: `--exclude-level self` hides the reference genome whose id is the
sheet's `ref`, and the NCBI label is that file's `species` column. If the index was built with
`normalize_taxonomy.py --curated`, that column already holds the curated species where there is one.

Tests: `tests/python/test_species_close_calib.py`.
