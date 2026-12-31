# #223: post-freeze calls with and without the 72 reference exclusions

Queries: 1206 post-freeze genomes, clean rebuild of the before and after indexes (same taxonomy, same sketches). Direction is against the truth table (NCBI lineage); no call is counted separately.

| rank | called before | called after | precision before | precision after | wrong to right | right to wrong | to no call | from no call | verdict |
|---|---|---|---|---|---|---|---|---|---|
| phylum | 1140 | 1141 | 1.000 | 1.000 | 0 | 0 | 0 | 1 | no changed calls |
| class | 1124 | 1125 | 1.000 | 0.999 | 0 | 0 | 0 | 1 | no changed calls |
| order | 1123 | 1124 | 0.997 | 0.996 | 0 | 0 | 0 | 1 | no changed calls |
| family | 1091 | 1095 | 0.994 | 0.994 | 0 | 0 | 0 | 4 | no changed calls |
| genus | 1007 | 1011 | 0.996 | 0.996 | 0 | 0 | 0 | 4 | no changed calls |
| species | 749 | 749 | 1.000 | 1.000 | 0 | 0 | 1 | 1 | no changed calls |

Species: 2 calls after are right at complex level only (a different species of the same complex, PopSeq species_complexes.csv; counted as right, flagged `species_close_in_complex`).

## changed calls attributed to the excluded genome that was the top hit before the change

| rank | direction | group | count |
|---|---|---|---|
| phylum | none->right | 43 | 1 |
| class | none->wrong | 43 | 1 |
| order | none->wrong | 43 | 1 |
| family | none->right | 43 | 1 |
| family | none->right | not excluded | 3 |
| genus | none->right | 43 | 1 |
| genus | none->right | not excluded | 3 |
| species | none->right | not excluded | 1 |
| species | right->none | 29 | 1 |

Groups: `43` = the label audit (reports/label_audit/exclude_ids.txt); `29` = 14 found by the truth-set leave-one-out run (#39) and 15 tier A/B genomes of the label hand-off report (reports/label_audit/upstream_report.md); `not excluded` = the top hit was not one of the 72.
