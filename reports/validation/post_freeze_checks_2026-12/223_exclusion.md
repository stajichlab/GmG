# #223: post-freeze calls with and without the 72 reference exclusions

Queries: 1257 post-freeze genomes, clean rebuild of the before and after indexes (same taxonomy, same sketches). Direction is against the truth table (NCBI lineage); no call is counted separately.

| rank | called before | called after | precision before | precision after | wrong to right | right to wrong | to no call | from no call | verdict |
|---|---|---|---|---|---|---|---|---|---|
| phylum | 1172 | 1173 | 1.000 | 1.000 | 0 | 0 | 0 | 1 | no changed calls |
| class | 1156 | 1157 | 1.000 | 0.999 | 0 | 0 | 0 | 1 | no changed calls |
| order | 1155 | 1156 | 0.995 | 0.994 | 0 | 0 | 0 | 1 | no changed calls |
| family | 1123 | 1127 | 0.989 | 0.989 | 0 | 0 | 0 | 4 | no changed calls |
| genus | 1036 | 1040 | 0.987 | 0.988 | 0 | 0 | 0 | 4 | no changed calls |
| species | 770 | 770 | 0.981 | 0.981 | 0 | 0 | 1 | 1 | no changed calls |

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
