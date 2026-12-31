## results.jsonl

1003 genomes in the sheet, 1003 records, 999 with a species vote. The gap is the ANI of the top hit minus the ANI of the best hit of another species of the same complex; `gap <= m` counts the genomes a margin m would flag.

### Every genome with a species vote

| complex | label | named species is | genomes | no other species within 0.1 | gap min | p05 | median | p95 | max | gap <= 0.0025 | gap <= 0.005 | gap <= 0.01 | gap <= 0.015 | gap <= 0.02 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| FFSC | curated | right | 3 | 0 | 0.0182 | 0.0193 | 0.0295 | 0.0483 | 0.0504 | 0 | 0 | 0 | 0 | 1 |
| FFSC | curated | wrong, other | 2 | 0 | 0.0763 | 0.0763 | 0.0765 | 0.0767 | 0.0767 | 0 | 0 | 0 | 0 | 0 |
| FFSC | curated | wrong, same complex | 1 | 0 | 0.0051 | 0.0051 | 0.0051 | 0.0051 | 0.0051 | 0 | 0 | 1 | 1 | 1 |
| FFSC | ncbi | wrong, other | 1 | 0 | 0.0043 | 0.0043 | 0.0043 | 0.0043 | 0.0043 | 0 | 1 | 1 | 1 | 1 |
| FLSC | ncbi | wrong, other | 1 | 1 |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 |
| FNSC | curated | right | 1 | 0 | 0.0664 | 0.0664 | 0.0664 | 0.0664 | 0.0664 | 0 | 0 | 0 | 0 | 0 |
| FNSC | curated | wrong, other | 2 | 0 | 0.0467 | 0.0467 | 0.0471 | 0.0476 | 0.0476 | 0 | 0 | 0 | 0 | 0 |
| FOSC | curated | wrong, same complex | 1 | 0 | 0.0043 | 0.0043 | 0.0043 | 0.0043 | 0.0043 | 0 | 1 | 1 | 1 | 1 |
| FOSC | ncbi | right | 799 | 0 | 0.0000 | 0.0017 | 0.0166 | 0.0209 | 0.0767 | 50 | 83 | 160 | 278 | 709 |
| FOSC | ncbi | wrong, other | 7 | 0 | 0.0051 | 0.0090 | 0.0295 | 0.0616 | 0.0664 | 0 | 0 | 1 | 1 | 3 |
| FOSC | ncbi | wrong, same complex | 25 | 0 | 0.0000 | 0.0000 | 0.0001 | 0.0147 | 0.0190 | 23 | 23 | 23 | 23 | 25 |
| FRSC | curated | right | 1 | 0 | 0.0394 | 0.0394 | 0.0394 | 0.0394 | 0.0394 | 0 | 0 | 0 | 0 | 0 |
| FSSC | curated | wrong, other | 1 | 1 |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 |
| FSSC | curated | wrong, same complex | 1 | 0 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0 | 0 | 0 | 0 | 1 |
| FSSC | ncbi | right | 63 | 0 | 0.0000 | 0.0007 | 0.0191 | 0.0601 | 0.0772 | 13 | 17 | 20 | 21 | 32 |
| FSSC | ncbi | wrong, other | 7 | 7 |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 |
| FSSC | ncbi | wrong, same complex | 21 | 0 | 0.0000 | 0.0000 | 0.0029 | 0.0347 | 0.0404 | 9 | 13 | 17 | 18 | 19 |
| RAC | ncbi | right | 70 | 0 | 0.0004 | 0.0006 | 0.0053 | 0.0272 | 0.0282 | 15 | 31 | 62 | 62 | 63 |
| RAC | ncbi | wrong, other | 1 | 1 |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 |
| RAC | ncbi | wrong, same complex | 4 | 0 | 0.0005 | 0.0005 | 0.0014 | 0.0432 | 0.0505 | 3 | 3 | 3 | 3 | 3 |

### Genomes with a species call (the flag applies to these)

| complex | label | named species is | genomes | no other species within 0.1 | gap min | p05 | median | p95 | max | gap <= 0.0025 | gap <= 0.005 | gap <= 0.01 | gap <= 0.015 | gap <= 0.02 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| FFSC | curated | right | 1 | 0 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0 | 0 | 0 | 0 | 1 |
| FNSC | curated | wrong, other | 2 | 0 | 0.0467 | 0.0467 | 0.0471 | 0.0476 | 0.0476 | 0 | 0 | 0 | 0 | 0 |
| FOSC | ncbi | right | 50 | 0 | 0.0001 | 0.0010 | 0.0049 | 0.0096 | 0.0476 | 12 | 26 | 48 | 48 | 48 |
| FOSC | ncbi | wrong, other | 1 | 0 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0.0182 | 0 | 0 | 0 | 0 | 1 |
| FOSC | ncbi | wrong, same complex | 1 | 0 | 0.0190 | 0.0190 | 0.0190 | 0.0190 | 0.0190 | 0 | 0 | 0 | 0 | 1 |
| FSSC | ncbi | right | 38 | 0 | 0.0153 | 0.0156 | 0.0226 | 0.0638 | 0.0772 | 0 | 0 | 0 | 0 | 11 |
| RAC | ncbi | right | 60 | 0 | 0.0006 | 0.0010 | 0.0055 | 0.0273 | 0.0282 | 9 | 25 | 53 | 53 | 53 |
| RAC | ncbi | wrong, other | 1 | 1 |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 |
| RAC | ncbi | wrong, same complex | 3 | 0 | 0.0005 | 0.0005 | 0.0007 | 0.0455 | 0.0505 | 2 | 2 | 2 | 2 | 2 |

### Wrong names (label: curated, else NCBI)

| label | named | genomes |
|---|---|---|
| Fusarium odoratissimum | Fusarium oxysporum | 8 |
| Fusarium oxysporum | Fusarium odoratissimum | 6 |
| Fusarium solani | Fusarium falciforme | 5 |
| Fusarium haematococcum | Fusarium solani | 3 |
| Rhizopus arrhizus | Rhizopus delemar | 3 |
| Fusarium veterinarium | Fusarium oxysporum | 3 |
| Fusarium solani | Fusarium keratoplasticum | 3 |
| Fusarium falciforme | Fusarium solani | 3 |
| Fusarium euwallaceae | Fusarium kuroshium | 2 |
| Fusarium nirenbergiae | Fusarium oxysporum | 2 |
| Fusarium solani | Fusarium vanettenii | 2 |
| Fusarium commune | Fusarium oxysporum | 2 |
| Fusarium oxysporum | Fusarium tardichlamydosporum | 2 |
| Fusarium keratoplasticum | Fusarium solani | 2 |
| Fusarium tardichlamydosporum | Fusarium oxysporum | 2 |
| Fusarium concentricum | Fusarium oxysporum | 2 |
| Fusarium metavorans | Fusarium solani | 1 |
| Fusarium phaseoli | Fusarium virguliforme | 1 |
| Fusarium protoensiforme | Fusarium piperis | 1 |
| Rhizopus delemar | Rhizopus stolonifer | 1 |
| Rhizopus delemar | Rhizopus arrhizus | 1 |
| Fusarium solani | [Neocosmospora] mangrovei | 1 |
| Fusarium illudens | Fusarium neocosmosporiellum | 1 |
| Fusarium foetens | Fusarium oxysporum | 1 |
| Neocosmospora pseudensiformis | Fusarium pseudensiforme | 1 |
| Fusarium liriodendri | Fusarium solani | 1 |
| Fusarium phialophorum | Fusarium oxysporum | 1 |
| Fusarium solani | Fusarium liriodendri | 1 |
| Fusarium inflexum | Fusarium oxysporum | 1 |
| Fusarium guangdongense | Fusarium proliferatum | 1 |
