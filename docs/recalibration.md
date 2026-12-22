# When to re-calibrate after a reference or taxonomy update (#48)

GmG's cutoffs (ANI per rank, vote consistency, the `not_fungal` gate of 0.90, the species cutoff of 0.9938) were calibrated on one reference.
A new release (more genomes, a newer NCBI taxonomy, genomes removed or decoys added) can move them. The rule is: **build the release, run the
release-stability check, and re-calibrate only if a rule below fires.** The check is `scripts/release_checks/release_compare.py` (exit code 3 = a rule fired); the
runs are `scripts/release_checks/25_release_stability.sbatch` and `26_release_stability_small.sbatch` (the same binary and `known` thresholds for the old
and the new release on the 1,257 post-freeze assemblies, the IndigoAg assemblies and the held-out non-fungal genomes), the golden panel is
`scripts/golden_check.py`.

## Rules (any one fires the trigger)

| # | rule | why this number |
|---|---|---|
| 1 | **Precision drops.** On the post-freeze set (truth = NCBI lineage), the precision of the calls made at any rank (all calls made, flagged or not: `weak_phylum` calls are kept, so they count) is below the lower end of the 95% Wilson interval of the previous release | a drop outside the noise of the previous measurement; 1,257 inputs give intervals of about +-0.01 at phylum to genus |
| 2 | **Called share moves.** The share of inputs with a genus or species call moves by more than 5 points | silent loss (or gain) of calls changes what users see even if the precision holds. The same applies to the **share of phylum calls flagged `weak_phylum`** (best-hit ANI < 0.85, #99): 5.9% of the post-freeze phylum calls in all four releases, with phylum precision 0.996 without the flag and 0.886 with it; a move of more than 5 points means the reference around the queries changed |
| 3 | **Confident calls churn.** More than 2% of inputs that are `ok` in both releases change their genus call **for a reason other than a deliberately removed top hit or a label update** (`release_compare.py` separates them) | taxonomy renames move a few percent of species names, genus calls should be steadier; more unexplained change means the genome set or the cutoffs moved. A removal changes the calls of the inputs whose nearest genome it was, by design (2026.10.3: 3 of 137 confident IndigoAg genus calls) |
| 4 | **The golden panel changes** (`scripts/golden_check.py` fails) | any change of a call, flag or ANI (> 0.0005) of the 17 pinned genomes must be understood before release |
| 5 | **The reference changes size or composition by more than 10%** (genomes, or clusters at 95%), or the taxonomy dump renames more than 5% of the species labels | cutoffs depend on how dense the reference is around a query |

A fired rule does not mean the thresholds are wrong, it means the check that they are right must be run again: `gmg bench` leave-out calibration on
the new index (`reports/validation/clade_calibration.md` is the previous one), the leave-one/species/genus-out truth-set run (`reports/validation/truth_set.md`)
and the stress tests. Record the decision, with the numbers, in `LOG.md` and in the release notes.

## The genus safety margin (#58; the family margin was reverted)

The genus cutoff carries a margin: the stricter of its previous value and a fit at precision 0.97 instead of 0.95. The family cutoff was also moved (ANI 0.7715 to 0.8837) and **reverted** on 2026-10-30: precision +0.7-1.4 points for 6-27 points fewer family calls
(`scripts/release_checks/margin_calibration.py`, `scripts/release_checks/35_margin_calibration.sbatch`; derivation `reports/validation/margin_derivation.md`; before/after
`reports/validation/margin_validation.md`). Other ranks keep the plain 0.95 fit, species because a margin collapses its coverage (0.55 to 0.11).
When a re-calibration is run, re-derive both: run `margin_calibration.py` with the new bench and the shipped `known` file, and copy the resulting
`min_consistency` for genus only (the family fit is not used). The cutoffs live in `Thresholds::default()` (crates/gmg-core/src/call.rs) and
`data/thresholds/bfd_s10000.{known,balanced}.json` (a unit test keeps the two equal), not in the index: changing them needs a new binary, not an index rebuild or a
new release asset.

## Low-ANI gate: shared hashes and reference size (#227)

The fixed gate accepts a call at phylum to family when the top hit has at least 5 shared hashes, ANI at least 0.7109 (0.7715 for family) and vote
consistency at least the rank's cutoff. At ANI 0.71 to 0.80 a query shares only a few hashes with its best hit, so the 5-hash cut, not the ANI cut, sets
the weakest calls. The question was whether those calls are less precise when the shared count is small, and whether the size of the reference that
was hit explains it.

Data: `gmg bench --mode log` (leave-genus-out), release 2026.10.5 at scaled 10000, all 23,597 queries (`bench/K1_macro_calibration/final/bench_log_s10000.tsv`).
Analysis: `scripts/release_checks/gate_by_hashes.py` (test `tests/python/test_gate_by_hashes.py`). The reference size is recovered from
`shared / containment_ref` of each reference genome. Reports on HPCC: `bench/A227_low_ani_gate/s10000_log.md` (as the bench runs) and `s10000_log_nodecoy.md` (queries whose best hit is a non-fungal decoy removed).

Findings (precision of the fixed gate's calls, phylum / class / order / family):

| view | phylum | class | order | family |
|---|---:|---:|---:|---:|
| fixed gate, bench as run (decoys included) | 0.715 (22,931 calls) | 0.674 (22,475) | 0.656 (21,049) | 0.598 (17,241) |
| fixed gate, decoy best hits removed | 0.946 (17,273) | 0.891 (16,943) | 0.855 (16,095) | 0.778 (13,249) |
| decoy-removed, plus reference < 10,000 hashes | 0.996 (16,322) | 0.936 (16,070) | 0.886 (15,482) | 0.800 (12,852) |

1. **Reference size is the dominant term.** Above 10,000 hashes at scaled 10000 (about 100 Mb of distinct 21-mers) precision is 0.06 to 0.22 at
   phylum to order for ANI below 0.90, and 0.86 on 7 calls at ANI 0.90 and above. Below that size it is 0.96 to 1.00 in every shared-hash bin. One
   reference genome (GCF_000001635.27, mouse, 200,255 hashes) is the best hit of 5,412 of the 23,593 queries in the bench run; these are decoy hits (see 3).
2. **The shared-hash dependence is mostly that effect.** Without a size control, precision rises with shared hashes (phylum 0.74 at 5-9, 0.87 at 10-19,
   0.92 at 20-49, 0.99 at 100-499). Within references below 10,000 hashes the bins are 0.96 to 1.00 from 5 shared hashes up. Above it, 0.06 to 0.10 at
   5 to 49 shared hashes and 0.07 at 50 to 99.
3. **Decoys.** `gmg bench` ranks without the decoy re-call that `gmg classify` makes for distant decoy hits (`crates/gmg-core/src/classify.rs`). So the
   bench as run overstates the decoy problem for users; the decoy-removed rows are closer to what the calls give on fungal queries, but are not
   the classify output. Measuring the classify path on the same 23,597 queries is not done.
4. **Chance-match expectation.** A uniform-random model of 64-bit hashes predicts about 1e-7 chance shared hashes for a 1,000-hash query against a
   200,000-hash reference, so the excess in large references is not random chance; it is probably shared repeat or conserved sequence (not checked).
   The expectation is therefore empirical: the ratio shared / (query hashes x reference hashes) ranks calls about as well as the reference size
   (decoy-removed phylum, precision of the top 90% and 75% of calls: ratio 0.981 and 0.991; reference size 0.991 and 0.992; ANI 0.949 and 0.964).

**Options** (decided 2026-12-21: option (b) is the default; see the last paragraph of this section):
* (a) Keep the fixed gate and document the reference-size effect (limitations).
* (b) Add a reference-size cap to the calls: a hit to a reference above about 1e8 bp (n_hashes x scaled) gives no call at phylum to family. At scaled 10000
  that is 10,000 hashes: it removes 951 of 17,273 decoy-removed phylum calls, 873 class, 613 order, 397 family, and about 9% of the removed phylum calls were right (84 of 951).
  The cap is in bp so that it transfers across scaled values (5,000 hashes at scaled 20000). The analysis covers phylum to family; by the decision it applies to genus and species too (at ANI below 0.90 they are not called in any case, so there it changes only the withheld code and removes tentative genera).
* The cap was checked on the `gmg classify` path (the decoy re-call) in #274: 6 of 199 Indigo fungi lose a phylum call, and 6 of 15 held-out non-fungal genomes and 1 of 81 decoys lose a wrong one.

**Scaled 20000** (`bench/A227_low_ani_gate/s20000_log.md`): an index built with `gmg build --scaled 20000` from the same sketches (23,597 genomes; the 80 decoys and 10 other genomes are not in the query set and were skipped), then the log-mode bench on all 23,593 queries with a hit.
This index has **no decoys**, so only the decoy-removed view is comparable (the as-benched s10000 view had them).

| scaled 20000, no decoys | phylum | class | order | family |
|---|---:|---:|---:|---:|
| fixed gate | 0.883 (19,815 calls) | 0.819 (19,368) | 0.782 (18,328) | 0.731 (14,518) |
| plus reference < 5,000 hashes (= 1e8 bp) | 0.985 (17,347) | 0.921 (16,989) | 0.865 (16,417) | 0.788 (13,426) |

* **The cap transfers in bp.** 5,000 hashes at scaled 20000 is the same 1e8 bp as 10,000 hashes at scaled 10000. The phylum precision gain is 0.883 to 0.985, against 0.946 to 0.996 at scaled 10000; the baseline is lower at 20000, so the cap's gain is larger there.
  The cap removes 2,468 phylum calls, about 17% of them right.
* **Reference size still dominates the ordering.** At 75% of phylum calls: ANI ordering 0.898, reference size 0.968, chance ratio 0.962.
* **The shared-hash dependence is not fully explained by size at scaled 20000.** Within references below 10,000 hashes (below 2e8 bp at this scaling), phylum precision is 0.86 at 5 to 9 shared hashes, 0.90 at 10 to 19, 0.95 at 20 to 49 and 0.98 at 50 to 99. At scaled 10000 the same hash bins (below 10,000 hashes, 1e8 bp) were 0.97 to 1.00, so the comparison is not exactly like for like, but the direction is clear. So at coarser scaling a small shared-hash count is less reliable even for ordinary references, which is the scaled dependence the issue asked about. A chance-match expectation that uses the reference size and the shared count would be needed to model that, and it is not tested here.

**Shared-hash-plus-size expectation, tested on held-out halves** (`scripts/release_checks/gate_expectation.py`, test in `tests/python/test_gate_by_hashes.py`; reports `bench/A227_low_ani_gate/exp_s10000.md` and `exp_s20000.md`).
Three candidate rules only remove calls from the fixed gate: a size cap in bp; a two-term rule `shared >= a + b*log10(bp/1e8)`; and the chance ratio `shared / (query hashes x reference hashes) >= c`. Each is fitted on even-indexed calls for the highest precision that keeps 90% or 75% of the calls, then scored on the odd-indexed calls. Held-out precision, phylum (calls kept in brackets):

| scaling | target | fixed gate | size cap | two-term | ratio |
|---|---|---:|---:|---:|---:|
| 10000, decoys removed | 90% | 0.945 | 0.995 (94%) | 0.971 (94%) | 0.980 (93%) |
| 10000, decoys removed | 75% | 0.945 | 0.996 (88%) | 0.980 (79%) | 0.986 (82%) |
| 20000, no decoys | 90% | 0.881 | 0.948 (92%) | 0.947 (89%) | 0.946 (91%) |
| 20000, no decoys | 75% | 0.881 | 0.992 (80%) | 0.969 (77%) | 0.983 (78%) |

* **The two-term rule never beats the size cap at the same kept share.** At scaled 10000 it keeps fewer calls for less precision; at 20000 it is level or worse.
* **The chance ratio is close behind**, and at 20000 with 75% kept it is slightly below the cap at a similar share. It is not a better expectation than reference size alone.
* **Family is a trade-off, not a clear win.** At scaled 10000, family held-out precision at 75% kept is 0.835 for the ratio (82.6% of calls kept) against 0.811 for the cap (90.2% kept).
* So a shared-hash term adds nothing beyond the reference-size cap at matched share, on these data. The earlier shared-hash dependence at scaled 20000 is absorbed by the size cap once the held-out calls are scored.

So the decision is: a reference-size cap in bp is supported at both scalings. A shared-hash term or a chance ratio is not better than the cap on held-out data, so neither is recommended.

**Decided (owner, 2026-12-21):** the cap of 1e8 bp (`DEFAULT_MAX_REF_BP`, `reference_too_large`) is the default for every rank, and `"max_ref_bp": null` switches it off. The validation tables in `reports/validation/` predate it and are re-measured by the release regression run (#228).

## What does not need re-calibration

* Adding or removing a handful of genomes (the 57 ambiguous-label genomes of 2026.10.3): run the check, expect the churn to be confined to the inputs
  whose nearest genome was removed (listed by `release_compare.py` under "old top hit excluded").
* A taxonomy-only refresh: genus and species labels move, ANI and calls do not; the check separates "same top hit, new label" from real changes.
* Decoys: they add `not_fungal` / `distant_non_fungal_hit` flags; fungal calls must not change (rule 3 catches it if they do).

## Cluster ids

`cluster` is the id of the 95% ANI centroid. Clusters are computed once per BFD build (`gmg cluster`) and carried unchanged into the releases, so the ids
are stable (identical across 2026.10, .1 and .2). Removing genomes can remove a centroid: `scripts/reseed_clusters.py` gives the cluster a new centroid
(the first remaining member in the BFD priority order) so that `cluster` never points at a genome that is not in the index. Re-run `gmg cluster` (and
treat every id as new) only when genomes are added.
