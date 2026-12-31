# #225: post-freeze precision with each genus weighted once, and without the largest genus

Largest genus: *Candidozyma* (316 genomes). Headline = all calls made; genus-weighted = mean over true genera with at least one call; without largest = all calls except that genus.

| rank | headline precision | called | genus-weighted precision | genera | without largest genus |
|---|---|---|---|---|---|
| phylum | 1.000 | 1141 | 1.000 | 153 | 1.000 |
| class | 0.999 | 1125 | 0.993 | 150 | 0.999 |
| order | 0.996 | 1124 | 0.983 | 149 | 0.995 |
| family | 0.994 | 1095 | 0.968 | 144 | 0.991 |
| genus | 0.996 | 1011 | 0.975 | 124 | 0.994 |
| species | 1.000 | 749 | 1.000 | 71 | 1.000 |

Species: 2 of the calls are right at complex level only (a different species of the same complex, PopSeq species_complexes.csv; counted as right, flagged `species_close_in_complex`).
