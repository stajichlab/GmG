# #222: representatives index against the full index with the same representatives as references

Queries: 7399 representative genomes (decoys and ids not in the index left out), the same on both sides. Bench mode loo, los and log; answerable queries only; each rank with the shipped default cutoffs.

## mode `loo`

| rank | n (answerable) | precision reps | precision full | difference (points) | called reps | called full |
|---|---|---|---|---|---|---|
| phylum | 7394 | 0.898 | 0.890 | 0.82 | 1.000 | 1.000 |
| class | 7245 | 0.894 | 0.890 | 0.34 | 0.998 | 0.998 |
| order | 7150 | 0.888 | 0.886 | 0.15 | 0.996 | 0.996 |
| family | 6945 | 0.874 | 0.878 | -0.40 | 0.992 | 0.993 |
| genus | 6275 | 0.832 | 0.839 | -0.66 | 0.990 | 0.990 |
| species | 0 | - | - | - | - | - |

## mode `los`

| rank | n (answerable) | precision reps | precision full | difference (points) | called reps | called full |
|---|---|---|---|---|---|---|
| phylum | 7394 | 0.898 | 0.890 | 0.82 | 1.000 | 1.000 |
| class | 7245 | 0.894 | 0.890 | 0.34 | 0.998 | 0.998 |
| order | 7150 | 0.888 | 0.886 | 0.15 | 0.996 | 0.996 |
| family | 6945 | 0.874 | 0.878 | -0.40 | 0.992 | 0.993 |
| genus | 6275 | 0.832 | 0.839 | -0.66 | 0.990 | 0.990 |
| species | 0 | - | - | - | - | - |

## mode `log`

| rank | n (answerable) | precision reps | precision full | difference (points) | called reps | called full |
|---|---|---|---|---|---|---|
| phylum | 7377 | 0.697 | 0.654 | 4.33 | 0.999 | 0.999 |
| class | 7191 | 0.650 | 0.626 | 2.38 | 0.997 | 0.997 |
| order | 7041 | 0.612 | 0.598 | 1.38 | 0.989 | 0.990 |
| family | 6352 | 0.571 | 0.568 | 0.39 | 0.973 | 0.973 |
| genus | 0 | - | - | - | - | - |
| species | 0 | - | - | - | - | - |

## decision (rule agreed in #222)

No rank from phylum to genus in any mode drops more than 1 point below the baseline: keep the representatives index and document the difference.
