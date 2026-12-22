# Precision by phylum at fixed cutoffs

thresholds: `shipped_default.thresholds.json`; queries: 70791; pools: novel; rows with fewer than 50 queries left out.


### phylum (min_ani 0.7109, min_consistency 0.5)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 23515 | 23271 | 0.712 | 0.990 |
| Ascomycota | 19339 | 19137 | 0.753 | 0.990 |
| Basidiomycota | 3209 | 3190 | 0.583 | 0.994 |
| Chytridiomycota | 88 | 85 | 0.035 | 0.966 |
| Glomeromycota | 60 | 60 | 0.850 | 1.000 |
| Kickxellomycota | 190 | 181 | 0.127 | 0.953 |
| Microsporidia | 163 | 154 | 0.130 | 0.945 |
| Mortierellomycota | 100 | 100 | 0.780 | 1.000 |
| Mucoromycota | 292 | 292 | 0.366 | 1.000 |
| **Ascomycota** | 19339 | 19137 | **0.753** | 0.990 |
| **all other phyla** | 4176 | 4134 | **0.525** | 0.990 |

### class (min_ani 0.7109, min_consistency 0.5)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 22955 | 22566 | 0.675 | 0.983 |
| Ascomycota | 19033 | 18725 | 0.702 | 0.984 |
| Basidiomycota | 3142 | 3092 | 0.579 | 0.984 |
| Chytridiomycota | 87 | 78 | 0.038 | 0.897 |
| Glomeromycota | 60 | 60 | 0.850 | 1.000 |
| Kickxellomycota | 189 | 171 | 0.135 | 0.905 |
| Mortierellomycota | 100 | 100 | 0.780 | 1.000 |
| Mucoromycota | 278 | 278 | 0.374 | 1.000 |
| **Ascomycota** | 19033 | 18725 | **0.702** | 0.984 |
| **all other phyla** | 3922 | 3841 | **0.540** | 0.979 |

### order (min_ani 0.7109, min_consistency 0.6)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 22633 | 21017 | 0.659 | 0.929 |
| Ascomycota | 18817 | 17532 | 0.684 | 0.932 |
| Basidiomycota | 3061 | 2832 | 0.560 | 0.925 |
| Chytridiomycota | 76 | 60 | 0.050 | 0.789 |
| Glomeromycota | 54 | 46 | 0.957 | 0.852 |
| Kickxellomycota | 185 | 130 | 0.108 | 0.703 |
| Mortierellomycota | 100 | 96 | 0.792 | 0.960 |
| Mucoromycota | 278 | 270 | 0.385 | 0.971 |
| **Ascomycota** | 18817 | 17532 | **0.684** | 0.932 |
| **all other phyla** | 3816 | 3485 | **0.532** | 0.913 |

### family (min_ani 0.7715, min_consistency 0.9)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 19986 | 16474 | 0.626 | 0.824 |
| Ascomycota | 16647 | 13972 | 0.637 | 0.839 |
| Basidiomycota | 2610 | 1947 | 0.624 | 0.746 |
| Kickxellomycota | 188 | 91 | 0.088 | 0.484 |
| Microsporidia | 53 | 25 | 0.080 | 0.472 |
| Mortierellomycota | 100 | 95 | 0.789 | 0.950 |
| Mucoromycota | 249 | 232 | 0.142 | 0.932 |
| **Ascomycota** | 16647 | 13972 | **0.637** | 0.839 |
| **all other phyla** | 3339 | 2502 | **0.561** | 0.749 |

### genus (min_ani 0.9000, min_consistency 0.9)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 21564 | 15879 | 0.969 | 0.736 |
| Ascomycota | 18008 | 13781 | 0.974 | 0.765 |
| Basidiomycota | 2761 | 1618 | 0.939 | 0.586 |
| Chytridiomycota | 58 | 21 | 1.000 | 0.362 |
| Glomeromycota | 53 | 17 | 0.941 | 0.321 |
| Kickxellomycota | 177 | 147 | 0.993 | 0.831 |
| Microsporidia | 93 | 31 | 0.968 | 0.333 |
| Mortierellomycota | 91 | 30 | 0.433 | 0.330 |
| Mucoromycota | 259 | 198 | 0.909 | 0.764 |
| **Ascomycota** | 18008 | 13781 | **0.974** | 0.765 |
| **all other phyla** | 3556 | 2098 | **0.932** | 0.590 |

### species (min_ani 0.9938, min_consistency 0.9)

| phylum | queries | calls | precision | coverage |
|---|---|---|---|---|
| all (pool) | 17952 | 13001 | 0.982 | 0.724 |
| Ascomycota | 15515 | 11744 | 0.984 | 0.757 |
| Basidiomycota | 1943 | 971 | 0.976 | 0.500 |
| Microsporidia | 78 | 52 | 1.000 | 0.667 |
| Mortierellomycota | 65 | 24 | 0.917 | 0.369 |
| Mucoromycota | 209 | 156 | 0.949 | 0.746 |
| **Ascomycota** | 15515 | 11744 | **0.984** | 0.757 |
| **all other phyla** | 2437 | 1257 | **0.972** | 0.516 |
