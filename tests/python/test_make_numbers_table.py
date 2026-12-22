"""Tests for scripts/make_numbers_table.py (#234): table selection from a report, and the committed numbers page.

The fixture is a small markdown report; the last test checks docs/numbers.md against the committed reports.
"""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("make_numbers_table", ROOT / "scripts" / "make_numbers_table.py")
mnt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mnt)

FIXTURE = """# Report

## truth

| from | to | changed |
|---|---|---|
| a | b | 3 |

| release | phylum | genus |
|---|---|---|
| old | 0.978 (0.98) | 0.994 (0.77) |
| new | 0.997 (0.95) | 0.994 (0.77) |

## reads

| release | phylum |
|---|---|
| old | 1.000 (1.00) |
"""


def test_the_first_table_with_the_required_header_is_copied_from_its_section():
    lines = FIXTURE.splitlines()
    sec = mnt.section_lines(lines, "truth")
    table = mnt.find_table(sec, ["release", "phylum", "genus"])
    assert table[0] == "| release | phylum | genus |"
    assert table[-1] == "| new | 0.997 (0.95) | 0.994 (0.77) |"
    assert len(table) == 4  # header, separator, two rows; the 'from' table is skipped


def test_a_section_stops_at_the_next_heading():
    lines = FIXTURE.splitlines()
    sec = mnt.section_lines(lines, "reads")
    assert all("0.997" not in line for line in sec)
    with pytest.raises(ValueError):
        mnt.find_table(sec, ["release", "genus"])


def test_the_committed_numbers_page_matches_its_reports():
    assert mnt.main(["--check"]) == 0
