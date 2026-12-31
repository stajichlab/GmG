# Post-freeze checks on the reference: representatives index, reference exclusions, per-genus precision (#222, #223, #225)

Made on 2026-12-28 with `scripts/release_checks/summarize_validation.sh` (summaries from `scripts/release_checks/validation_summaries.py`) from the post-freeze runs: 1,257 NCBI fungal assemblies released after the BFD freeze, no quality filter (`data/validation/post_freeze.meta.tsv`), and the bench runs on the 7,399 fungal representatives. Per-genome results are kept on the HPCC (about 570 KB each); the reports here are the summaries only.

- `222_reps_vs_fullreflist.md`: the representatives index (`bfd-reps-2026.10.5-s20000`) against the full index with the same representatives as references. Rule agreed in #222: a drop of more than 1 point at phylum to genus in any mode is a failure. Result: no drop; the representatives index keeps its own thresholds. Leave-out (loo) and leave-species-out (los) are identical on the representatives index because no species there has two genomes.
- `223_exclusion.md`: calls on the 1,257 post-freeze genomes with and without the 72 reference exclusions (before and after indexes rebuilt from one taxonomy, `scripts/hpcc/20_clean_rebuild.sbatch`). Result: no call changes between right and wrong at any rank; the exclusions add at most 4 calls at a rank (from no call to a call); precision changes by at most 0.1 point. Verdict: no detectable effect. Caveat: the rebuild uses the current NCBI taxonomy (new_taxdump md5 14d395f15d06a042ee4e293199573ff3), not the release's, so the numbers are compared with each other, not with the release.
- `225_genus.md`: post-freeze precision with each genus weighted once, and without the largest genus (*Candidozyma*, 316 genomes). Result on the rebuilt truth table (below; 1,206 genomes): genus precision 0.996 headline, 0.975 genus-weighted over 124 genera, 0.994 without *Candidozyma*; species 1.000 over 749 calls (2 right at complex level). On 2026-12-28: genus 0.988 / 0.924 / 0.982.

## Truth table rebuilt, 2026-12-30/31 (#290, #303)

The truth table used on 2026-12-28 was written by `select_post_freeze.py` before #247 (#221), so it had a species for only 52 of the
1,257 genomes and species precision rested on 39 calls. `data/validation/post_freeze.meta.tsv` is rebuilt by
`analysis/gmg_validation/relabel_post_freeze.py` (job `scripts/hpcc/23_post_freeze_truth.sbatch`):

- taxid from PopSeq `fungi_assemblies.csv.gz`, lineage from the clean rebuild's taxdump (md5 14d395f1…, the taxonomy of the indexes
  scored here) through `scripts/rankedlineage.py`; PopSeq `curated_species` where set (none of these genomes);
- placeholder names (sp., cf., aff.) and hybrid names (`A x B`, owner decision in #290) have no species;
- **51 genomes PopSeq suppresses are dropped** (`suppressed_assemblies.csv.gz`, owner decisions in #303): the 49 of the Indian
  Biological Data Centre (identical genomes deposited twice under names of different genera) and two single mislabelled deposits,
  GCA_062012681.1 (filed as *Paracoccidioides brasiliensis*, an *Aspergillus*: ANI 0.993 to *A. clavatophorus*) and GCA_061350615.1
  (filed as *Alternaria alstroemeriae*, a *Neoscytalidium*: ANI 0.990 to *N. dimidiatum*). 1,206 genomes remain, 1,125 with a species.
- `species_in_bfd` / `genus_in_bfd` against the clean after index's own references. Details: `truth_rebuild_290.md`.

**Same-complex species calls are right at complex level** (owner decision in #290): with PopSeq `species_complexes.csv`
(`--complexes`), a species call of another species of the truth's complex counts as right and is reported on its own line. Two calls:
GCA_062009920.1, *Fusarium solani* called *F. falciforme* (both FSSC; top hit ANI 0.997), and GCA_062034329.1, *Rhizopus delemar*
called *R. arrhizus* (ANI 0.999; the *R. arrhizus* complex, var. *arrhizus* and var. *delemar* of Dolatabadi et al. 2014, stajichlab/PopSeq#71).
GmG is to flag such calls `species_close_in_complex`.

GmG's calls were not rerun. `222_reps_vs_fullreflist.md` does not read the truth table and is unchanged. The clean indexes still hold
30 IBDC reference genomes; the reference gate (#303, #304) keeps them out of the next build.

| rank | 2026-12-28: precision, genus-weighted (called) | rebuilt: precision, genus-weighted (called) |
|---|---|---|
| family | 0.989, 0.950 (1,127) | 0.994, 0.968 (1,095) |
| genus | 0.988, 0.924 (1,040) | 0.996, 0.975 (1,011) |
| species | 1.000, 1.000 (39) | 1.000, 1.000 (749; 2 at complex level) |

Without *Candidozyma* (316 genomes): genus 0.994. Most of the genus-weighted gain comes from dropping the suppressed genomes, whose
names disagreed with their genomes (#303). #223 is still "no detectable effect" at every rank (species: 0 calls changed between right
and wrong; one to and one from no call).

Remaining wrong genus calls (no species call is wrong):

| genome | truth (NCBI) | GmG genus call | top hit, ANI |
|---|---|---|---|
| GCA_061372425.1 | *Cantharellus* | *Macrolepiota* | GCA_027475525.1, 0.962 |
| GCA_062024683.1 | *Phoma* | *Lizonia* | GCA_009982855.1, 0.947 |
| GCA_980649455.1 | *Yamadazyma* | *Metschnikowia* | GCA_980651575.1, 0.963 |
| GCA_987087495.1 | *Barnettozyma* | *Komagataea* | GCA_964187715.1, 0.960 |
