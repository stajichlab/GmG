"""Fixture tests for scripts/release_checks/precision_by_phylum.py (#224): precision per phylum at fixed cutoffs.

Synthetic rows only: no benchmark data, no network. The script is imported from its file.
"""
import importlib.util
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "precision_by_phylum", ROOT / "scripts" / "release_checks" / "precision_by_phylum.py")
pbp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pbp)

RANKS = pbp.RANKS


def frame(rows):
    """rows: (phylum, correct, ani). Every rank gets the same vote; the rows are log-mode queries that are
    answerable at every rank (true taxon present in the reference)."""
    recs = []
    for i, (phylum, correct, ani) in enumerate(rows):
        rec = {"id": f"q{i}", "mode": "log", "ani": ani, "phylum_true": phylum, "species_true": f"{phylum} sp {i % 3}",
               "genus_true": f"{phylum} g", "query_hashes": 1000, "top_shared": 500, "n_ref": 10}
        for r in RANKS:
            true = phylum if r == "phylum" else f"{r}-{phylum}"
            rec[f"{r}_true"] = true
            rec[f"{r}_top"] = true if correct else f"{r}-other"
            rec[f"{r}_vote"] = true if correct else f"{r}-other"
            rec[f"{r}_cons"] = 1.0
            rec[f"{r}_ans"] = True
        recs.append(rec)
    d = pd.DataFrame(recs)
    d["vote_ok"] = False  # recomputed per rank by rank_frame
    return d


def test_precision_is_split_by_phylum_and_the_rest_is_pooled():
    rows = [("Ascomycota", True, 0.99)] * 60 + [("Basidiomycota", True, 0.99)] * 30 + [("Basidiomycota", False, 0.99)] * 30
    d = frame(rows)
    th = {"min_ani": [0.9] * 6, "min_consistency": [0.5] * 6}
    text = "\n".join(pbp.rows_for(d, th, min_n=50))
    assert "| Ascomycota | 60 | 60 | 1.000 |" in text
    assert "| Basidiomycota | 60 | 60 | 0.500 |" in text
    # the rest of the pool is every phylum but Ascomycota: 60 calls, 30 correct
    assert "| **all other phyla** | 60 | 60 | **0.500** |" in text


def test_phyla_below_the_minimum_are_left_out_but_the_pool_is_kept():
    rows = [("Ascomycota", True, 0.99)] * 60 + [("Chytridiomycota", False, 0.99)] * 10
    d = frame(rows)
    th = {"min_ani": [0.9] * 6, "min_consistency": [0.5] * 6}
    text = "\n".join(pbp.rows_for(d, th, min_n=50))
    assert "Chytridiomycota | 10" not in text
    assert "| all (pool) | 70 | 70 | 0.857 |" in text


def test_a_withheld_rank_has_no_table():
    rows = [("Ascomycota", True, 0.99)] * 60
    d = frame(rows)
    th = {"min_ani": [0.9, 0.9, 0.9, 0.9, 0.9, 1.01], "min_consistency": [0.5] * 6}
    text = "\n".join(pbp.rows_for(d, th, min_n=50))
    assert "### species\n\nno cutoff (rank withheld)." in text
    assert "### phylum (min_ani 0.9000" in text


def test_shipped_default_file_matches_call_rs():
    """The shipped-default cutoffs used for the report are the ones in call.rs (Thresholds::default)."""
    import json
    import re
    src = (ROOT / "crates" / "gmg-core" / "src" / "call.rs").read_text()
    body = src[src.index("fn default() -> Self"):]
    def arr(name):
        m = re.search(name + r":\s*\[([^\]]*)\]", body)
        return [float(v) for v in m.group(1).split(",")]
    shipped = json.loads((ROOT / "scripts" / "release_checks" / "shipped_default.thresholds.json").read_text())
    assert shipped["min_ani"] == arr("min_ani")
    assert shipped["min_consistency"] == arr("min_consistency")
