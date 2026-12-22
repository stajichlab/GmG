# Numbers of the current release

> **Generated** by `scripts/make_numbers_table.py` from the validation reports. Do not edit by hand: change the report, then run the script.

Every table is copied from the report named under it. Binary and index are in the report's header. For the history, see [limitations.md](limitations.md) and [reports/validation/](../reports/validation/).

## Truth set, leave-one-out (652 RefSeq genomes; new strain of a known species); thresholds `known` (the balanced default)

Source: `reports/validation/release_regression/v0.4.0-candidate_vs_2026.10.5-ca8e3b9.md`, section "truth". Rows: precision of the calls made, per rank; called share in brackets.

| release | phylum | class | order | family | genus | species |
|---|---|---|---|---|---|---|
| v2026.10.5-ca8e3b9 | 0.978 (0.98) | 0.971 (0.98) | 0.968 (0.97) | 0.986 (0.92) | 0.994 (0.77) | 0.949 (0.39) |
| candidate-9d86e88 | 0.997 (0.95) | 0.989 (0.96) | 0.988 (0.95) | 0.998 (0.91) | 0.994 (0.77) | 0.972 (0.39) |

## Independent assemblies (1,257 NCBI assemblies not in the reference, no quality filter); thresholds `known` (the balanced default)

Source: `reports/validation/release_regression/v0.4.0-candidate_vs_2026.10.5-ca8e3b9.md`, section "postfreeze". Rows: precision of the calls made, per rank; called share in brackets.

| release | phylum | class | order | family | genus | species |
|---|---|---|---|---|---|---|
| v2026.10.5-ca8e3b9 | 0.990 (0.95) | 0.991 (0.94) | 0.988 (0.94) | 0.984 (0.91) | 0.988 (0.84) | 1.000 (0.75) |
| candidate-9d86e88 | 1.000 (0.93) | 0.999 (0.93) | 0.994 (0.93) | 0.989 (0.90) | 0.988 (0.84) | 1.000 (0.75) |

## *Coccidioides* read sets (558 sets, at most 100,000 reads each); thresholds `known` (the balanced default)

Source: `reports/validation/release_regression/v0.4.0-candidate_vs_2026.10.5-ca8e3b9.md`, section "reads". Rows: precision of the calls made, per rank; called share in brackets.

| release | phylum | class | order | family | genus | species |
|---|---|---|---|---|---|---|
| v2026.10.5-ca8e3b9 | 1.000 (1.00) | 0.996 (1.00) | 0.996 (1.00) | 0.995 (1.00) | 0.995 (1.00) | 0.994 (0.95) |
| candidate-9d86e88 | 1.000 (1.00) | 0.996 (1.00) | 0.996 (1.00) | 0.995 (1.00) | 0.995 (1.00) | 0.998 (0.95) |
