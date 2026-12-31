# Post-freeze truth table rebuilt (#290)

- old table: `data/validation/post_freeze.meta.tsv` (as of 2026-10-28)
- PopSeq assemblies: `PopSeq catalog/kingdom/fungi_assemblies.csv.gz`
- taxdump: `bench/K3_validation_222_223/clean/tax (new_taxdump md5 14d395f15d06a042ee4e293199573ff3)`
- curated species: `PopSeq catalog/labels/assembly_labels.csv.gz`
- suppressed: `PopSeq catalog/labels/suppressed_assemblies.csv.gz`

| count | value |
|---|---|
| dropped: suppressed by PopSeq | 51 |
| genomes | 1206 |
| genomes, before | 1257 |
| species filled | 1073 |
| species named, after | 1125 |
| species named, before | 52 |
| species_in_bfd False -> True | 995 |

## taxid, curated-species and suppression changes

| genome | what | old | new |
|---|---|---|---|
| GCA_061350615.1 | dropped (PopSeq suppressed) | — |  |
| GCA_062012681.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397245.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397325.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397335.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397345.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397375.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397415.1 | dropped (PopSeq suppressed) | — |  |
| GCA_982397425.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986280935.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986280965.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281005.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281045.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281055.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281105.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281295.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281305.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281435.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281585.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281605.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281635.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281655.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281665.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281675.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986281685.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986341945.1 | dropped (PopSeq suppressed) | — |  |
| GCA_986341985.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135445.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135455.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135465.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135475.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135485.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135495.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135515.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135525.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135545.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135585.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135605.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135615.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135625.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135635.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135685.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135695.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135715.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135725.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135735.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135745.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988135765.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988205085.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988225255.1 | dropped (PopSeq suppressed) | — |  |
| GCA_988225395.1 | dropped (PopSeq suppressed) | — |  |

Placeholder and hybrid names have no species. Suppressed genomes come from PopSeq `catalog/labels/suppressed_assemblies.csv.gz`
(stajichlab/PopSeq#70, branch of 2026-12-31: the Indian Biological Data Centre and two single mislabelled deposits). The reference
metadata for `species_in_bfd` / `genus_in_bfd` is the clean after index's own (`meta_after.tsv.fungi`, the index the runs were scored
on, same taxonomy); with the repo's newer `data/external/bfd_meta.tsv` 22 genomes in 19 genera would wrongly move to `genus_in_bfd True`.
