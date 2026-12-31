#!/usr/bin/env python3
"""Check that the figures quoted in docs/limitations.md still come from their validation reports (#289).

docs/numbers.md is copied from the reports by scripts/make_numbers_table.py. The prose of docs/limitations.md is written by
hand, so each figure in it is listed here with the report it came from and the exact text that report must contain.
The check fails when either side changes alone: the prose no longer says the figure (a hand edit), or the report no longer
has it (a new regression run, which then needs the prose updated).

usage: check_limitations_figures.py        (exit 1 and a list of the mismatches, or 0)
Add an entry when a new figure is quoted in limitations.md from a report.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROSE = ROOT / "docs" / "limitations.md"
REG = "reports/validation/release_regression/v0.4.0-candidate_vs_2026.10.5-ca8e3b9.md"

# (text as it must appear in docs/limitations.md, report path, text the report must contain, what it is)
FIGURES = [
    ("0.978 / 0.971 / 0.968 / 0.986 / 0.994", REG,
     "0.978 (0.98) | 0.971 (0.98) | 0.968 (0.97) | 0.986 (0.92) | 0.994 (0.77)", "truth set, gmg-ca8e3b9, precision by rank"),
    ("0.997 / 0.989 / 0.988 / 0.998 / 0.994", REG,
     "0.997 (0.95) | 0.989 (0.96) | 0.988 (0.95) | 0.998 (0.91) | 0.994 (0.77)", "truth set, gmg 0.4.0, precision by rank"),
    ("0.990, 0.991, 0.988, 0.984, 0.988", REG,
     "0.990 (0.95) | 0.991 (0.94) | 0.988 (0.94) | 0.984 (0.91) | 0.988 (0.84)", "post-freeze, gmg-ca8e3b9, precision by rank"),
    ("phylum 1.000, class 0.999, order 0.994, family 0.989, genus 0.988", REG,
     "1.000 (0.93) | 0.999 (0.93) | 0.994 (0.93) | 0.989 (0.90) | 0.988 (0.84)", "post-freeze, gmg 0.4.0, precision by rank"),
    ("27 changed", REG, "652 | 14 | 27 (4.1%)", "truth set: calls changed between binaries"),
    ("the genus precision is 0.996 over all calls, but 0.975 when each genus counts once across 124 genera, and 0.994 without *Candidozyma*",
     "reports/validation/post_freeze_checks_2026-12/225_genus.md",
     "| genus | 0.996 | 1011 | 0.975 | 124 | 0.994 |", "post-freeze (truth rebuilt, #290/#303), genus headline, genus-weighted and without Candidozyma"),
    ("species 1.000 over 749 calls, two of them right at complex level only",
     "reports/validation/post_freeze_checks_2026-12/225_genus.md",
     "| species | 1.000 | 749 | 1.000 | 71 | 1.000 |", "post-freeze (truth rebuilt, #290/#303), species headline, same-complex calls right"),
    ("0.686 / 0.659 / 0.573", "reports/validation/truth_set.md", "0.686", "reference exclusions: leave-genus-out, before"),
    ("0.768 / 0.707 / 0.652", "reports/validation/truth_set.md", "0.768", "reference exclusions: leave-genus-out, after the first 57"),
]


def check(prose_path=PROSE, root=ROOT, figures=FIGURES):
    """Return the list of mismatches (empty when every figure is in both the prose and its report)."""
    prose = Path(prose_path).read_text()
    problems = []
    for text, report, must, what in figures:
        if text not in prose:
            problems.append(f"prose lacks '{text}' ({what})")
        rp = Path(root) / report
        if not rp.exists():
            problems.append(f"report missing: {report} ({what})")
        elif must not in rp.read_text():
            problems.append(f"{report} lacks '{must}' ({what})")
    return problems


def main(argv=None):
    problems = check()
    if problems:
        print("docs/limitations.md figures out of step with their reports:", file=sys.stderr)
        for p in problems:
            print(f"  - {p}", file=sys.stderr)
        return 1
    print(f"all {len(FIGURES)} figures match their reports")
    return 0


if __name__ == "__main__":
    sys.exit(main())
