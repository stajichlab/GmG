# Documentation index

Start with the top-level [README](../README.md) and [plan.md](../plan.md) (the current design). Each document below is one of:

- **guide**: how to do something; check the commands against `--help` before a run.
- **reference**: what a file, flag or number means.
- **plan (open)**: a plan or proposal whose items are not all done. Read it for intent, not for current numbers.
- **history**: an earlier plan, kept for the record. Does not describe the code now.
- **hand-off**: notes for whoever continues a line of work, dated.

## Guides

| Document | Kind | Notes |
|---|---|---|
| [tutorial.md](tutorial.md) | guide | The one tutorial: reference, genomes, reads, popsketch, trust and validation. Its runnable steps are checked by CI |
| [popsketch-tutorial.md](popsketch-tutorial.md) | guide | `popsketch` from reads to a population report |
| [popsketch.md](popsketch.md) | reference | Every `popsketch` stage, output and flag |
| [index-distribution.md](index-distribution.md) | reference | Which index to download and how it is pinned |
| [web.md](web.md) | reference | The browser pages: what runs where, and what leaves the browser |
| [marker-mode.md](marker-mode.md) | guide | Marker-sequence mode (FusariumID) |
| [releasing.md](releasing.md) | guide | How a release is cut and checked |
| [qc.md](qc.md) | reference | QC flags and what they mean |
| [taxonomy.md](taxonomy.md) | reference | Taxonomy used for labels and ranks |
| [recalibration.md](recalibration.md) | guide | How the thresholds are refitted |

## Results and limits

| Document | Kind | Notes |
|---|---|---|
| [results-schema.md](results-schema.md) | reference | Output files and columns; the two ANI definitions |
| [limitations.md](limitations.md) | reference | Measured precision and what the numbers do not cover |
| [report-mockup/](report-mockup/) | reference | Example report layout |

## Plans and proposals (open)

These describe intent. Some items are done and some are not; the status of each is in the document, not here.

| Document | Kind | Notes |
|---|---|---|
| [popstruct-plan.md](popstruct-plan.md) | plan (open) | Population-structure design; the step table records what changed |
| [validation-plan.md](validation-plan.md) | plan (open) | What remains to validate, in order |
| [plan_feasibility_tests.md](plan_feasibility_tests.md) | plan (open) | Feasibility tests for the population layer |
| [plan_popsra_scaleup.md](plan_popsra_scaleup.md) | plan (open) | Scaling popsketch to SRA sets |
| [plan_web_sketches.md](plan_web_sketches.md) | plan (open) | Browser sketching |

## History and hand-offs

| Document | Kind | Notes |
|---|---|---|
| [history/plan.md](history/plan.md) | history | The original design, before the current [plan.md](../plan.md) |
| [handoff_popsketch_2026-11-06.md](handoff_popsketch_2026-11-06.md) | hand-off | State of the popsketch and web work at 2026-11-06 |

The validation numbers quoted in older documents can be superseded. The current accuracy table is in [limitations.md](limitations.md).
