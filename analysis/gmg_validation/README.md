# analysis/gmg_validation/

These are the investigations and validation studies of gmg, the taxonomy classifier. They are not needed to build, release or run GmG
(that set is in [scripts/](../../scripts/README.md)). The results are in `reports/validation/`, `reports/label_audit/` and `LOG.md`.
The popsketch studies are in `analysis/popgen_cocci/` and `analysis/popgen_sra/`.

The files moved here from `scripts/`, `scripts/hpcc/` and `scripts/compare/` on 2026-11-06. `LOG.md` and `CHANGELOG.md` still show the old paths.
The jobs still read `scripts/hpcc/env.sh` and call the scripts with `$GMG_REPO/analysis/gmg_validation/...`. Several jobs
take a private checkout (`REPO=`, `READS_SCRIPTS=`, `STRESS2_REPO=`): that checkout must have this layout.

| topic (issue) | jobs (`hpcc/`) | main scripts |
|---|---|---|
| leave-out benchmarks, representatives, clean bench | 06, 07, 40_bench_i5 | `novelty_curve.py`, `heldout_calibration.py` (#38) |
| external assemblies and simulated reads (stage 5/6) | 05, 10 | `select_external.py`, `select_post_freeze.py`, `prep_external.py`, `score_guess.py`, `score_reads.py`, `make_sim_reads.sh`, `dl_ncbi_batches.sh` |
| real reads: Coccidioides, RNA-seq, absent species (#32, #43) | 11, 12, 14, 27_rna_exclusion, 29_reads_by_status.sh, 40_reads_i5 | `make_cocci_truth.py`, `make_rna_truth.py`, `reads_summary.py` |
| truth set (#39) | 20_truth_summary, 21-24, 40_truth_score_i5 | `make_truth_set.py`, `make_truth_sheets.py`, `validate_run.py`, `blank_decoy_calls.py`, `review_disagreements.py`, `truth_set_tables.py`, `truth_set_release_table.py` |
| external validation sets (#40) | 20_external_set | `score_by_name.py`, `external_report.py` |
| stress, contamination, hybrids (#41) | 13, 16, 20_contam, 28_thalia_check, 30_stress2, 31_real_hybrids | `stress_sim.py`, `stress_score.py`, `stress2_*.py`, `contam_sim.py`, `fetch_small_inputs.py` |
| reads titration and SRA reads (#42) | 25_reads_titration, 30_sra_plan, 31_sra_harvest, 32_sra_titration | `make_reads_sheet.py`, `name_truth.py`, `sra_*.py`, `reads_vs_assembly.py` |
| reads abundance cutoff and coverage (#32) | 32_reads_calibration, 33_coverage_sim | `reads_calibration_*.py`, `sim_reads.py` |
| long reads (#44) | 35_long_reads_pilot, 36_long_reads_sim, 37_long_reads_real, 38_long_reads_build, 39 | `long_reads_*.py`, `sim_long_reads.py` |
| contaminated reads and read mixtures (#45) | 26_reads_spike, 32_mix_build, 33_mix_plan, 34 | `reads_spike*.py`, `mix_plan.py`, `mix_reads.py`, `mix_score.py` |
| mixture detector (#31) | 35_mixdet_* | `mix_asm.py`, `mixture_eval.py` |
| tool comparison (#46) | `compare/` | `compare/*.py` |
| ANI clusters: purity, skani check, stability (#47, #48) | 27_cluster_skani | `analyze_clusters.py`, `cluster_vs_skani.py`, `cluster_stability.py` |
| golden panel, Linux parity and performance (#49) | 28_parity_linux, 29_perf_linux | `make_golden_panel.py`, `perf_native.sh` |
| genus safety margin (#58) | 36_margin_external, 37_margin_score | `margin_tables.py` |
| label audit (#14) | | `find_label_suspects.py`, `make_upstream_report.py` |
