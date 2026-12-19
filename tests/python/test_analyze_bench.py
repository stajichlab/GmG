"""Fixture tests for the per-taxon calibration helpers of scripts/release_checks/analyze_bench.py (#224).

Synthetic rows only: no benchmark data, no network. The helpers are imported from the script file.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("analyze_bench", ROOT / "scripts" / "release_checks" / "analyze_bench.py")
ab = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ab)


def frame(rows):
    """rows: (species, phylum, correct, ani)"""
    d = pd.DataFrame(rows, columns=["species_true", "phylum_true", "vote_ok", "ani"])
    d["species_true"] = d["species_true"].astype(str)
    d["genus_true"] = d["species_true"].str.split().str[0]
    d["cons"] = 1.0
    d["voted"] = True
    d["vote_ok"] = d["vote_ok"].astype(bool)
    return d


def test_macro_precision_is_lower_when_one_taxon_dominates_the_calls():
    # one heavily sampled species that is always right, nine species with one query each that are wrong
    rows = [("Big one", "Ascomycota", True, 0.99)] * 90 + [(f"Small {i}", "Basidiomycota", False, 0.99) for i in range(9)]
    d = frame(rows)
    m = ab.at_threshold(d, "species", 0.9, 0.5)
    assert m["precision_query"] > 0.9
    assert m["precision_taxon_macro"] < 0.6  # (1 + 0) / 10 taxa averaged: 0.5
    assert m["taxa"] == 10
    assert m["phyla"] == 2


def test_cap_per_taxon_limits_the_heavily_sampled_taxa():
    rows = [("A x", "Ascomycota", True, 0.99)] * 100 + [("B y", "Ascomycota", True, 0.99)] * 5
    d = frame(rows)
    capped = ab.cap_per_taxon(d, "species", 10)
    counts = capped.groupby("species_true").size().to_dict()
    assert counts == {"A x": 10, "B y": 5}
    assert ab.cap_per_taxon(d, "species", 0) is d  # 0 means no cap


def test_spread_is_ordered_and_needs_enough_taxa():
    rng = np.random.default_rng(3)
    rows = []
    for t in range(30):
        cut = 0.9 + 0.005 * (t % 5)
        for _ in range(20):
            ani = float(rng.uniform(0.85, 1.0))
            rows.append((f"Sp{t} a", "Ascomycota", ani >= cut, ani))
    d = frame(rows)
    sp = ab.threshold_spread(d, 0.95, "species", n_boot=20, seed=2)
    assert sp is not None and sp[0] <= sp[1] <= sp[2]
    few = frame([("Only a", "Ascomycota", True, 0.99)] * 30)
    assert ab.threshold_spread(few, 0.95, "species", n_boot=5) is None
