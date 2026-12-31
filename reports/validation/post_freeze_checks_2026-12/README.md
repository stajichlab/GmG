# Post-freeze checks on the reference: representatives index, reference exclusions, per-genus precision (#222, #223, #225)

Made on 2026-12-28 with `scripts/release_checks/summarize_validation.sh` (summaries from `scripts/release_checks/validation_summaries.py`) from the post-freeze runs: 1,257 NCBI fungal assemblies released after the BFD freeze, no quality filter (`data/validation/post_freeze.meta.tsv`), and the bench runs on the 7,399 fungal representatives. Per-genome results are kept on the HPCC (about 570 KB each); the reports here are the summaries only.

- `222_reps_vs_fullreflist.md`: the representatives index (`bfd-reps-2026.10.5-s20000`) against the full index with the same representatives as references. Rule agreed in #222: a drop of more than 1 point at phylum to genus in any mode is a failure. Result: no drop; the representatives index keeps its own thresholds. Leave-out (loo) and leave-species-out (los) are identical on the representatives index because no species there has two genomes.
- `223_exclusion.md`: calls on the 1,257 post-freeze genomes with and without the 72 reference exclusions (before and after indexes rebuilt from one taxonomy, `scripts/hpcc/20_clean_rebuild.sbatch`). Result: no call changes between right and wrong at any rank; the exclusions add at most 4 calls at a rank (from no call to a call); precision changes by at most 0.1 point. Verdict: no detectable effect. Caveat: the rebuild uses the current NCBI taxonomy (new_taxdump md5 14d395f15d06a042ee4e293199573ff3), not the release's, so the numbers are compared with each other, not with the release.
- `225_genus.md`: post-freeze precision with each genus weighted once, and without the largest genus (*Candidozyma*, 316 genomes). Result on the rebuilt truth table (below; 1,208 genomes): genus precision 0.994 headline, 0.971 genus-weighted over 124 genera, 0.991 without *Candidozyma*; species 0.997 over 749 calls, 0.993 genus-weighted over 71 genera. On 2026-12-28: genus 0.988 / 0.924 / 0.982.

## Truth table rebuilt, 2026-12-30/31 (#290, #303)

The truth table used on 2026-12-28 was written by `select_post_freeze.py` before #247 (#221), so it had a species for only 52 of the
1,257 genomes and species precision rested on 39 calls. `data/validation/post_freeze.meta.tsv` is rebuilt by
`analysis/gmg_validation/relabel_post_freeze.py` (job `scripts/hpcc/23_post_freeze_truth.sbatch`):

- taxid from PopSeq `fungi_assemblies.csv.gz`, lineage from the clean rebuild's taxdump (md5 14d395f1…, the taxonomy of the indexes
  scored here) through `scripts/rankedlineage.py`; PopSeq `curated_species` where set (none of these genomes);
- placeholder names (sp., cf., aff.) and hybrid names (`A x B`, owner decision in #290) have no species;
- **the 49 genomes of the Indian Biological Data Centre are dropped** (PopSeq `suppressed_assemblies.csv.gz`, owner decision in #303:
  identical genomes deposited twice under names of different genera, so their labels are not truth). 1,208 genomes remain.
- `species_in_bfd` / `genus_in_bfd` against the clean after index's own references. Details: `truth_rebuild_290.md`.

GmG's calls were not rerun. `222_reps_vs_fullreflist.md` does not read the truth table and is unchanged. The clean indexes still hold
30 IBDC reference genomes; the reference gate (#303) keeps them out of the next build.

| rank | 2026-12-28: precision, genus-weighted (called) | rebuilt: precision, genus-weighted (called) |
|---|---|---|
| family | 0.989, 0.950 (1,127) | 0.992, 0.965 (1,097) |
| genus | 0.988, 0.924 (1,040) | 0.994, 0.971 (1,013) |
| species | 1.000, 1.000 (39) | 0.997, 0.993 (749) |

Without *Candidozyma* (316 genomes): genus 0.991, species 0.995. Most of the genus-weighted gain comes from dropping the IBDC
genomes, whose names disagreed with their identical copies in the reference (#303); the rest of the change at species is the new
truth. #223 is still "no detectable effect" at every rank (species: 0 calls changed between right and wrong; one to and one from no call).

Remaining wrong calls:

| rank | genome | truth (NCBI) | GmG call | top hit, ANI |
|---|---|---|---|---|
| species | GCA_062009920.1 | *Fusarium solani* | *F. falciforme* | GCA_027945395.1, 0.997 (both FSSC) |
| species | GCA_062034329.1 | *Rhizopus delemar* | *R. arrhizus* | GCA_058380225.1, 0.999 (*R. delemar* is often treated as *R. arrhizus* var. *delemar*) |
| genus | GCA_061350615.1 | *Alternaria* | *Neoscytalidium* | GCA_900092665.1, 0.990 |
| genus | GCA_062012681.1 | *Paracoccidioides* | *Aspergillus* | GCA_059737245.1, 0.993 |
| genus | GCA_061372425.1 | *Cantharellus* | *Macrolepiota* | GCA_027475525.1, 0.962 |
| genus | GCA_062024683.1 | *Phoma* | *Lizonia* | GCA_009982855.1, 0.947 |
| genus | GCA_980649455.1 | *Yamadazyma* | *Metschnikowia* | GCA_980651575.1, 0.963 |
| genus | GCA_987087495.1 | *Barnettozyma* | *Komagataea* | GCA_964187715.1, 0.960 |

The two genus calls at ANI ≥ 0.99 to a genome of another genus (*Alternaria* → *Neoscytalidium*, *Paracoccidioides* → *Aspergillus*)
look like mislabelled or contaminated deposits rather than classifier errors; they are candidates for the same check as #303.
