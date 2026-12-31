# Post-freeze checks on the reference: representatives index, reference exclusions, per-genus precision (#222, #223, #225)

Made on 2026-12-28 with `scripts/release_checks/summarize_validation.sh` (summaries from `scripts/release_checks/validation_summaries.py`) from the post-freeze runs: 1,257 NCBI fungal assemblies released after the BFD freeze, no quality filter (`data/validation/post_freeze.meta.tsv`), and the bench runs on the 7,399 fungal representatives. Per-genome results are kept on the HPCC (about 570 KB each); the reports here are the summaries only.

- `222_reps_vs_fullreflist.md`: the representatives index (`bfd-reps-2026.10.5-s20000`) against the full index with the same representatives as references. Rule agreed in #222: a drop of more than 1 point at phylum to genus in any mode is a failure. Result: no drop; the representatives index keeps its own thresholds. Leave-out (loo) and leave-species-out (los) are identical on the representatives index because no species there has two genomes.
- `223_exclusion.md`: calls on the 1,257 post-freeze genomes with and without the 72 reference exclusions (before and after indexes rebuilt from one taxonomy, `scripts/hpcc/20_clean_rebuild.sbatch`). Result: no call changes between right and wrong at any rank; the exclusions add at most 4 calls at a rank (from no call to a call); precision changes by at most 0.1 point. Verdict: no detectable effect. Caveat: the rebuild uses the current NCBI taxonomy (new_taxdump md5 14d395f15d06a042ee4e293199573ff3), not the release's, so the numbers are compared with each other, not with the release.
- `225_genus.md`: post-freeze precision with each genus weighted once, and without the largest genus (*Candidozyma*, 316 genomes). Result: genus precision 0.988 headline, 0.924 genus-weighted over 133 genera, 0.982 without *Candidozyma*; species 0.984 headline over 767 calls, 0.904 genus-weighted over 79 genera, 0.973 without *Candidozyma* (truth table of 2026-12-30, below).

## Truth table rebuilt, 2026-12-30 (#290)

The truth table used on 2026-12-28 was written by `select_post_freeze.py` before #247 (#221), so it had a species for only 52 of the
1,257 genomes and species precision rested on 39 calls. `data/validation/post_freeze.meta.tsv` is rebuilt for the same genomes by
`analysis/gmg_validation/relabel_post_freeze.py` (job `scripts/hpcc/23_post_freeze_truth.sbatch`): taxid from PopSeq
`fungi_assemblies.csv.gz`, lineage from the clean rebuild's taxdump (md5 14d395f1…, the taxonomy of the indexes scored here),
PopSeq `curated_species` where set (none of these 1,257), placeholder names (sp., cf., aff.) and hybrid names (`A x B`, owner decision in #290) left blank. Details: `truth_rebuild_290.md`.

- 1,176 genomes now have a species (52 before); 1,040 of those species are in the clean after index (`species_in_bfd`). The four *Cryptococcus* AD hybrids have none.
- Lineage above species is unchanged for every genome, so phylum to genus in `223_exclusion.md` and `225_genus.md` are as before;
  `222_reps_vs_fullreflist.md` does not read the truth table and is unchanged. GmG's calls were not rerun.

| species rank | before (52 with a species) | after (1,176) |
|---|---|---|
| calls scored (after index) | 39 | 767 |
| precision, headline | 1.000 | 0.984 |
| precision, genus-weighted | 1.000 (8 genera) | 0.904 (79 genera) |
| precision without *Candidozyma* | 1.000 | 0.973 |
| #223: calls changed right/wrong by the exclusions | 0 | 0 (one call to no call, one from no call) |

The 12 wrong species calls:

| genome | truth (NCBI) | GmG call | truth species in reference | note |
|---|---|---|---|---|
| GCA_062009920.1 | *Fusarium solani* | *F. falciforme* | yes | both FSSC |
| GCA_062034329.1 | *Rhizopus delemar* | *R. arrhizus* | yes | *R. delemar* is often treated as *R. arrhizus* var. *delemar* |
| GCA_988135515.1 | *Aspergillus austwickii* | *A. flavus* | yes | section *Flavi* |
| GCA_988135725.1 | *Aspergillus latus* | *A. nidulans* | yes | *A. latus* is an allodiploid hybrid (Steenwyk et al. 2020) |
| GCA_988135545.1 | *Aspergillus tennesseensis* | *A. sydowii* | yes | section *Nidulantes* |
| GCA_988135745.1 | *Cladosporium endophyticum* | *Zasmidium cellare* | yes | other genus |
| GCA_988225255.1 | *Lichtheimia ornata* | *Zychaea mexicana* | yes | other genus |
| GCA_988135715.1 | *Arachniotus flavoluteus* | *Ophidiomyces ophidiicola* | no | new species, other genus |
| GCA_988135685.1 | *Arthrographis arxii* | *Eremomyces bilateralis* | no | new species, other genus |
| GCA_988135465.1 | *Ephemerocybe marculenta* | *Coprinopsis cinerea* | no | new species, other genus |
| GCA_988135445.1 | *Epicoccum thailandicum* | *Macroventuria anomochaeta* | no | new species, other genus |
| GCA_988135495.1 | *Gymnascella dankaliensis* | *Coccidioides immitis* | no | new species, other genus |

Ten of the 12 are GCA_988135xxx or GCA_988225xxx assemblies, including all seven called as a species of another genus; those seven
are worth a look, since a species call should not cross genera (#303).

The four *Cryptococcus neoformans* x *C. deneoformans* AD hybrids have no species truth: a hybrid name is not a species GmG can call, and
three of them, called *C. neoformans*, would otherwise count as wrong.
