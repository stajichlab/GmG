# Absent-species test for the reads species cutoff (#226)

Question: does a read set from a species that is **not** in the reference get a species call, at the reads cutoff?
Five close species pairs from five phyla, each the closest cross-species pair in the release (skani ANI 98.4-99.0%).

## Method

* `scripts/release_checks/absent_species.py` (this branch): `pick` chooses per phylum the pair with ANI closest to 99.0%
  (from the release skani tables plus a skani run on Mucoromycota and Mortierellomycota, which the release clusters do not cover),
  then `sheet` writes the read sets and `score` tabulates them. `pairs.tsv` is the pick, `sheet.tsv` the read sets.
* Absent species (`abs`): simulated reads (150 bp, 0.1% substitutions, 5x and 20x, `analysis/gmg_validation/sim_reads.py`) of one
  of its genomes, classified with `gmg run --exclude-level species`, which hides **every** genome of that species from the reference.
  Any species call is wrong.
* Control (`ctl`): reads of the relative's genome, classified with `--exclude-level self` (only that genome hidden), so the relative
  is still in the reference. Its species calls measure sensitivity. Run only where the relative has at least two genomes (all five do).
* Index: `bfd-2026.10.5-s10000.gmgi`, binary `gmg` of branch `calibration/ref-size-cap-227` (the reference-size cap is on, 1e8 bp).
* Job: HPCC `bench/A226_species_cutoff/run_absent.sbatch` (job 33433017), outputs in `runs/`.

## Results (`absent_species_table.md`)

| reads cutoff | absent sets | named a species | named the relative | genus call | control sets | control named its species |
|---|---|---|---|---|---|---|
| 0.99 (the reads value; see note) | 10 | 6 (60%) | 4 | 10 | 10 | 2 (20%) |
| 0.985 | 10 | 10 (100%) | 8 | 10 | 10 | 4 (40%) |
| 0.98 | 10 | 10 (100%) | 8 | 10 | 10 | 4 (40%) |

Note: for read sets the code lowers any cutoff above 0.99 to 0.99 (`classify.rs`, `READS_SPECIES_MIN_ANI`), so the runs with
0.9938 and 0.99 are the same test; the table shows that row once, as 0.99. A reads cutoff of 0.9938 is therefore not what the code
currently runs.

Per pair (absent species, relative, closest ANI, absent-set species calls at 0.99):

| phylum | absent species | relative | ANI to relative | absent sets named |
|---|---|---|---|---|
| Ascomycota | *Candida africana* | *C. albicans* | 99.38 | 2 of 2 (*C. albicans*) |
| Mortierellomycota | *Haplosporangium bisporale* | *Podila humilis* | 99.46 | 2 of 2 (*Podila verticillata*, not the relative) |
| Mucoromycota | *Rhizopus delemar* | *R. arrhizus* | 99.15 | 2 of 2 (*R. arrhizus*) |
| Basidiomycota | *Auricularia auricula-judae* | *A. heimuer* | 98.95 | 0 (named at 0.985) |
| Microsporidia | *Hamiltosporidium magnivora* | *H. tvaerminnensis* | 98.80 | 0 (named at 0.985) |

## What it shows

1. **The reads cutoff 0.99 is not enough for these pairs.** Three of five absent species are named, because their relatives are at
   ANI 99.15-99.46. Read ANI does not separate them at 0.99; a cutoff of 0.9938 (the assembly value) would still name the
   Ascomycota and Mortierellomycota pairs, whose ANI is above it.
2. **The existing claim (0.6% of sets at 0.99, `reports/validation/cocci_absent_species.md`) comes from one pair** (*C. immitis* vs
   *C. posadasii*, ANI 97.6-98.0%), which is not close enough to show the problem. It does not generalise to pairs near 99%.
3. **Sensitivity cannot be read from these controls.** Where the relative's own other genome is below 0.99 ANI (*Auricularia*, *Hamiltosporidium*),
   the relative cannot be named even with its own genome present, so the control is zero for reasons of within-species ANI, not of
   the cutoff. The *Haplosporangium* relative (*Podila humilis*) is named *P. verticillata* by its other genome, which is labelled as
   *P. verticillata* (a possible label question for `GCA_025603085.1`); that one is also counted as not named.

## Limits

* Five pairs, one absent genome each, and simulated reads (substitution errors only, no indels). Real read sets would differ in
  error profile; the Coccidioides test used real reads.
* Two read depths (5x, 20x). Read-set ANI does not change much between them here.

## Decision needed (owner)

Keep `READS_SPECIES_MIN_ANI` = 0.99 and document that reads from a species within about 0.5% ANI of a reference species are named
that species; or raise the reads cutoff (the test suggests above 0.9946 for these pairs, which is above the assembly cutoff and
would cost species sensitivity that the controls cannot measure yet). The code change and the validation tables follow the decision.
