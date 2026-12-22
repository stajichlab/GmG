#!/usr/bin/env python3
"""Generate docs/numbers.md: the current release numbers, copied from the validation reports (#234).

usage: make_numbers_table.py [--check]

Each entry in SOURCES names a report, a section of it (the nearest `## heading` that contains the text) and the first
table in that section with the required header cells. The table is copied verbatim, so the page cannot disagree with the
report it came from. `--check` regenerates the page in memory and exits 1 if docs/numbers.md is not what the reports say
(run it after a new regression run, then regenerate with no argument).

Only the release-precision tables are listed here. The prose in docs/limitations.md keeps its own figures; this page is
the one place to look for the numbers of the current binary.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "numbers.md"
REG = "reports/validation/release_regression/v0.4.0-candidate_vs_2026.10.5-ca8e3b9.md"

# (caption, report file, section heading text, header cells the table must have, what the rows are)
SOURCES = [
    ("Truth set, leave-one-out (652 RefSeq genomes; new strain of a known species); thresholds `known` (the balanced default)", REG, "truth",
     ["release", "phylum", "genus", "species"],
     "precision of the calls made, per rank; called share in brackets"),
    ("Independent assemblies (1,257 NCBI assemblies not in the reference, no quality filter); thresholds `known` (the balanced default)", REG, "postfreeze",
     ["release", "phylum", "genus", "species"],
     "precision of the calls made, per rank; called share in brackets"),
    ("*Coccidioides* read sets (558 sets, at most 100,000 reads each); thresholds `known` (the balanced default)", REG, "reads",
     ["release", "phylum", "genus", "species"],
     "precision of the calls made, per rank; called share in brackets"),
]


def section_lines(lines, heading):
    """The lines under the first `## ` heading that contains `heading` (up to the next `## ` or `# ` heading)."""
    start = None
    for i, line in enumerate(lines):
        if line.startswith("## ") and heading in line:
            start = i + 1
            break
    if start is None:
        raise ValueError(f"no section '{heading}'")
    end = len(lines)
    for j in range(start, len(lines)):
        if lines[j].startswith("#"):
            end = j
            break
    return lines[start:end]


def cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def find_table(lines, need):
    """The first markdown table in `lines` whose header has every cell in `need`, as a list of lines."""
    i = 0
    while i < len(lines):
        if lines[i].lstrip().startswith("|") and i + 1 < len(lines) and set(cells(lines[i + 1])) and all(
                set(c) <= set("-: ") for c in cells(lines[i + 1])):
            header = cells(lines[i])
            if all(n in header for n in need):
                j = i + 2
                rows = []
                while j < len(lines) and lines[j].lstrip().startswith("|"):
                    rows.append(lines[j])
                    j += 1
                return lines[i:i + 2] + rows
            i = i + 2
        else:
            i += 1
    raise ValueError(f"no table with {need}")


def render(root=ROOT):
    out = [
        "# Numbers of the current release",
        "",
        "> **Generated** by `scripts/make_numbers_table.py` from the validation reports. Do not edit by hand: change the report, then run the script.",
        "",
        "Every table is copied from the report named under it. Binary and index are in the report's header. For the history, see [limitations.md](limitations.md) and [reports/validation/](../reports/validation/).",
        "",
    ]
    for caption, path, heading, need, what in SOURCES:
        lines = (root / path).read_text().splitlines()
        table = find_table(section_lines(lines, heading), need)
        out += [f"## {caption}", "", f"Source: `{path}`, section \"{heading}\". Rows: {what}.", ""]
        out += table + [""]
    return "\n".join(out).rstrip() + "\n"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    text = render()
    if "--check" in argv:
        current = OUT.read_text() if OUT.exists() else ""
        if current != text:
            print(f"{OUT.relative_to(ROOT)} is out of date with its reports: run scripts/make_numbers_table.py", file=sys.stderr)
            return 1
        print("numbers page is up to date")
        return 0
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
