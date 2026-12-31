# Post-freeze truth table rebuilt (#290)

- old table: `data/validation/post_freeze.meta.tsv` (as of 2026-10-28)
- PopSeq assemblies: `PopSeq e6a0c80 catalog/kingdom/fungi_assemblies.csv.gz`
- taxdump: `bench/K3_validation_222_223/clean/tax (new_taxdump md5 14d395f15d06a042ee4e293199573ff3)`
- curated species: `PopSeq e6a0c80 catalog/labels/assembly_labels.csv.gz`

| count | value |
|---|---|
| genomes | 1257 |
| species filled | 1124 |
| species named, after | 1176 |
| species named, before | 52 |
| species_in_bfd False -> True (against the clean after index's references) | 1040 |
| taxdump: cls from tax_name | 649 |
| taxdump: family from tax_name | 12109 |
| taxdump: genus from tax_name | 147533 |
| taxdump: order from tax_name | 2210 |
| taxdump: phylum from tax_name | 343 |
| taxdump: placeholder and hybrid species blanked | 1583363 |
| taxdump: species from tax_name | 2841252 |

The reference metadata for `species_in_bfd` / `genus_in_bfd` is the clean after index's own (`meta_after.tsv.fungi`, the index the
runs were scored on, same taxonomy). With the repo's `data/external/bfd_meta.tsv` (regenerated 2026-11-18, #212) 22 genomes in 19
genera would move to `genus_in_bfd True` although the clean index has no genome of those genera.

Hybrid names (`A x B`) count as no species, like placeholders (owner decision in #290): the four *Cryptococcus neoformans* x *C. deneoformans* genomes have no species truth.
