# Species complexes: floor, margin and the complex mixture check (#294)

Decisions of 2026-12-29 (owner, issue #294): FusariumID is the authority for complex membership, except the
*F. graminearum* species complex (FGSC), which comes from a published list (Aoki et al. 2012). PopSeq owns the table
(`catalog/labels/species_complexes.csv`, stajichlab/PopSeq#65); GmG downloads it. A tie between two FusariumID species
counts for both. Labels are trusted only within marker distance 0.01 over at least 4 loci. GmG reports FOSC instead
of a species; other complexes are an annotation. A complex mixture gets a warning, not a change of call.

Code: `crates/gmg-core/src/complexes.rs` (table, `COMPLEX_MIN_ANI`, `COMPLEX_MIN_MARGIN`), `call.rs` (`complex_call`),
`classify.rs` (`complex_mixture_scan`, `COMPLEX_MIXTURE_MIN_*`), `index.rs` (`explained_by_group`). Runs:
`bench/F294_complex_calibration/` (binary 94679a4, index: clean rebuild of 2026.10.5, s10000; table: PopSeq branch
`species-complexes-table`, 947 names). Per-genome output stays on the cluster
(`~/projects/GmG/bench/F294_complex_calibration/`).

## The rule

1. **Floor.** A complex is considered only when the top hit is at ANI 0.97 or more (was 0.98).
2. **Margin.** The best hit in the complex must be at least 0.01 ANI closer than the best hit of another complex.
   Otherwise the complex is `resolved: false`: not reported in the TSV and not collapsed. Hits whose species is not in
   the table, or has a provisional name (`sp.`, `cf.`, ...), have no known complex and do not count.
3. **Complex mixture.** When a resolved complex is reported, the query hashes are split as in the genus mixture
   detector (#31), with reference genomes grouped by the complex of their species. `complex_mixture_suspected` when
   the second complex explains at least 1% of all query hashes, at least 20 hashes, at least half of them in one of
   its genomes, and at least half of the hashes the called complex does not explain.

## Floor: all-pairs genome ANI

`scripts/release_checks/complex_ani_check.py` on bench F1's all-pairs genome ANI (2,111 fusarioid genomes, scale
1000), with 2,032 trusted labels:

| complex | genomes | species | weakest link between its species | nearest genome of another complex | check |
|---|---|---|---|---|---|
| FOSC | 797 | 34 | 0.9810 (*F. foetens* - *F. oxysporum*) | 0.9574 (FNSC, *F. commune*) | pass at 0.97 |
| FGSC | 442 | 15 | 0.9829 | 0.9741 (FSAMSC) | annotation only |
| FSSC | 169 | 31 | 0.8942 | 0.8348 (FOSC) | annotation only |

The floor of 0.97 sits in the 0.024-wide gap between 0.957 and 0.981. Without the marker quality filter, four FOSC
genomes with failed marker calls looked like FFSC or FSAMSC genomes at ANI 0.997.

## Run A: each genome with its own genome hidden

2,032 genomes with a trusted label in one complex.

| | complex reported, right | wrong complex | unresolved | no complex |
|---|---|---|---|---|
| all references | 1,710 | 14 | 147 | 161 |
| 30 mislabelled references hidden (see below) | 1,857 | 0 | 0 | 175 |

- **FOSC** 717 of 797 right, 80 unresolved, none wrong. All 80 are unresolved because of one reference,
  GCA_002196585.2 (FUS01): NCBI files it as *F. fujikuroi* (FFSC), and FusariumID calls it *F. nirenbergiae* (FOSC) at
  marker distance 0.0005 over 5 loci. With that genome hidden, 797 of 797 are right.
- **FGSC** 442 of 442 right. **FSSC** 94 right, 75 without a complex (the floor is above most FSSC distances; FSSC is
  an annotation only).
- The 14 wrong calls are 9 FCCSC genomes called FLSC, 2 FFBSC called FFSC, 1 FLSC called FtorSC, and 2 FFSC genomes
  called FOSC, whose species was then withheld. All 14 come from reference genomes whose NCBI name is in another
  complex than their FusariumID label.

## Run B: each genome with every genome of its NCBI species hidden

| | complex reported, right | wrong complex | unresolved | no complex |
|---|---|---|---|---|
| all references | 915 | 52 | 733 | 332 |
| 30 mislabelled references hidden | 1,645 | 0 | 18 | 369 |

With *F. oxysporum* hidden, FUS01 becomes the nearest hit of 654 FOSC genomes (and the cause of 36 more), so 690
FOSC genomes are unresolved. The 52 wrong calls include 40 genomes called FOSC: FFSC (*F. circinatum*, *F. sacchari*),
FNSC (*F. commune*) and FRSC (*F. redolens*) genomes whose nearest remaining reference is filed by NCBI as
*F. oxysporum* but labelled by FusariumID in their own complex.

## The 30 mislabelled references

30 of the 2,032 labelled reference genomes have an NCBI species in a different complex than their trusted FusariumID
label: NCBI FLSC / FusariumID FCCSC 9 (the FCCSC was split from the FLSC), NCBI FOSC / FusariumID FFSC 6, FNSC 3, FRSC
1, FSSC 1, NCBI FFSC / FusariumID FOSC 1 (FUS01), and 9 others. The list is
`~/projects/GmG/bench/F294_complex_calibration/final/ncbi_vs_fid_complex.tsv`.

**Checked by genome ANI** (`bench/F294_complex_calibration/confirm_labels.py`, 2026-12-30): for each of the 30, the
nearest genome with a trusted label (leaving out all 30) is in the FusariumID complex, and the best genome of the
NCBI complex is 0.036-0.21 further (`final/confirm_labels.tsv`). So all 30 are confirmed at the complex level by
evidence independent of the markers; the species name within the complex rests on the markers alone where the nearest
genome carries another label (e.g. the 9 *F. juglandicola*, whose nearest labelled genome is *F. celtidicola*).
Proposed curations are in a PopSeq issue. **Caution:** they were chosen with the
same FusariumID labels the runs are scored against, so the drop to 0 wrong calls is partly by construction. What it
does show is that every wrong and unresolved call in runs A and B traces to these 30 references, not to the rule.

## Complex mixture check

**Clean genomes.** Run A flags 2 of 2,032 genomes: GCA_002234285.1 (Fol3; NCBI *F. proliferatum*, FusariumID FFSC)
with 12% of its hashes from FOSC, and GCA_011033575.1 (*F. oxysporum*) with 1% from FSSC. Fol3 is also in the label
audit with an *Aspergillus* neighbour (`reports/label_audit/log_conflicts.tsv`), so both may be real contamination.
Run B flags 1 (Fol3); with the 30 mislabelled references hidden, 5 (Fol3 and four FOSC genomes with 1-10% FFSC
hashes: GCA_002234015.1, GCA_002234045.1, GCA_016163925.1, GCA_019054795.1). UNMEASURED: whether those four are
contaminated.

**Why the fraction-of-rest rule is 0.5 (the genus detector documents 0.3).** With 0.3, run B flagged six
*F. proliferatum* genomes with 2% FOSC hashes at 0.35-0.38 of the rest; every mixture of the first draw that passed the other three rules had 0.58 or more. Without a fraction-of-rest rule,
run A flagged 8 clean genomes, five of them for a small sister complex (FLSC/FtorSC, FSAMSC/FTSC) at 0.06-0.17 of the
rest.

**In-silico mixtures** (three draws, seeds 1-3; a base genome plus 100 kb pieces of a genome of another complex; the
contaminant genome hidden from every query, so the second complex is found from its other genomes):

| base | contaminant | 2% of bases | 5% | 10% | 20% | base complex still called |
|---|---|---|---|---|---|---|
| FOSC | FSSC | 20/22 | 22/22 | 22/22 | 22/22 | 22/24 |
| FOSC | FFSC | 3/22 | 14/22 | 15/22 | 21/22 | 22/24 |
| FOSC | FNSC | 0/22 | 0/22 | 0/22 | 10/22 | 22/24 |
| FSSC | FOSC | 5/9 | 9/9 | 9/9 | 9/9 | 9/12 |
| FGSC | FOSC | 11/12 | 11/12 | 12/12 | 12/12 | 12/12 |
| FGSC | FSAMSC | 7/12 | 7/12 | 8/12 | 8/12 | 12/12 |

Flagged counts are over the mixtures whose base complex was still called (the scan runs only then). A complex far
from the base (FSSC in FOSC, FOSC in FGSC) is found from about 2% of the bases. A sister complex is found late or not
at all: FNSC is at genome ANI 0.957 from FOSC, and about 800 FOSC reference genomes hold most of an FNSC genome's
hashes, so they count as explained by FOSC. FFSC detection depends on the contaminant genome (at 5%: 7, 7 and 0 of 8 in the three draws). FSAMSC in FGSC: the
contaminant genome of one draw was not found at any share (0 of 4), the other two at every share (3-4 of 4). The genus
detector flagged none of the mixtures (both organisms are *Fusarium*).

## Not done

- Margin and floor were not refitted by holding out whole species clusters (#294, Fable review): the floor is set from
  the all-pairs gap and the margin (0.01) is not calibrated beyond runs A and B.
- The 30 mislabelled references stay in the reference until the owner decides (hide them in the index build, or carry
  PopSeq's curated labels into it).
- About 25 reference species names in the table's genera have no complex (e.g. *F. virguliforme*, *F. tucumaniae*):
  FusariumID has no record under those names (`complex_ani_check.py --index-meta`).
