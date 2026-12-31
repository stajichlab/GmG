"""Fixture tests for scripts/release_checks/validation_summaries.py (#222, #223, #225).

The fixtures are small enough to count by hand: each expected number below is worked out from the rows written here.
"""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("validation_summaries", ROOT / "scripts/release_checks/validation_summaries.py")
vs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vs)

RANKS = vs.RANKS


def truth_row(qid, genus, species="s", phylum="Ascomycota"):
    return {"phylum": phylum, "class": "C", "order": "O", "family": "F", "genus": genus, "species": species}


def result_row(calls, top_hit=""):
    return {"calls": {r: calls.get(r, "") for r in RANKS}, "top_hit": top_hit}


def test_exclusion_verdict_needs_twice_as_many_fixes_as_breaks():
    truth = {
        # phylum: fixed x2 (wrong -> right), broken x1 (right -> wrong): 2 >= 2*1, helped
        "a1": truth_row("a1", "G1", phylum="Ascomycota"), "a2": truth_row("a2", "G1"), "a3": truth_row("a3", "G1"),
    }
    before = {
        "a1": result_row({"phylum": "Basidiomycota"}, top_hit="X1"),
        "a2": result_row({"phylum": "Basidiomycota"}, top_hit="X2"),
        "a3": result_row({"phylum": "Ascomycota"}, top_hit="Y"),
    }
    after = {
        "a1": result_row({"phylum": "Ascomycota"}),
        "a2": result_row({"phylum": "Ascomycota"}),
        "a3": result_row({"phylum": "Basidiomycota"}),
    }
    stats = vs.exclusion_stats(before, after, truth, excluded_ids={"X1", "X2"}, groups={"X1": "43", "X2": "29"})
    s = stats["phylum"]
    assert s["counts"]["wrong->right"] == 2
    assert s["counts"]["right->wrong"] == 1
    assert s["prec_before"] == pytest.approx(1 / 3)
    assert s["prec_after"] == pytest.approx(2 / 3)
    assert s["attr"][("wrong->right", "43")] == 1
    assert s["attr"][("wrong->right", "29")] == 1
    md = vs.exclusion_md(stats, len(truth))
    assert "| phylum | 3 | 3 | 0.333 | 0.667 | 2 | 1 | 0 | 0 | helped |" in md


def test_exclusion_no_call_counts_separately_and_no_change_is_reported():
    truth = {"b1": truth_row("b1", "G1"), "b2": truth_row("b2", "G1")}
    before = {"b1": result_row({"genus": "G1"}, top_hit="Z"), "b2": result_row({"genus": "G1"}, top_hit="Z")}
    after = {"b1": result_row({}), "b2": result_row({"genus": "G1"})}
    stats = vs.exclusion_stats(before, after, truth, excluded_ids={"Z"}, groups={"Z": "43"})
    assert stats["genus"]["counts"]["right->none"] == 1
    assert stats["genus"]["counts"]["right->wrong"] == 0
    md = vs.exclusion_md(stats, 2)
    assert "| genus | 2 | 1 |" in md  # called before 2, after 1
    assert "no changed calls" in vs.exclusion_md(vs.exclusion_stats(before, before, truth, set(), {}), 2)


def test_genus_lines_headline_macro_and_without_largest():
    # G1 has 3 genomes (largest), G2 has 1. Calls: G1 right, right, wrong; G2 right.
    truth = {
        "c1": truth_row("c1", "G1"), "c2": truth_row("c2", "G1"), "c3": truth_row("c3", "G1"), "c4": truth_row("c4", "G2"),
    }
    results = {
        "c1": result_row({"genus": "G1"}), "c2": result_row({"genus": "G1"}), "c3": result_row({"genus": "G9"}),
        "c4": result_row({"genus": "G2"}),
    }
    s = vs.genus_stats(results, truth)["genus"]
    assert s["largest"] == "G1"
    assert s["headline"] == pytest.approx(3 / 4)                 # 3 right of 4 calls
    assert s["genus_weighted"] == pytest.approx((2 / 3 + 1) / 2)  # G1 2/3 and G2 1/1, each genus once
    assert s["without_largest"] == pytest.approx(1.0)             # only c4 is outside G1, and it is right
    assert s["genera"] == 2


def test_reps_baseline_rule_only_a_drop_of_more_than_one_point_counts():
    def entry(p):
        return {"n": 100, "called": 0.9, "precision": p}

    keys = [("loo", r, lab) for r in RANKS for lab in ("reps index", "full index, reps as references")]
    close = {k: entry(0.95) for k in keys}
    assert "No rank from phylum to genus" in vs.reps_baseline_md(close, 100)
    # a higher precision on the representatives index is not a failure
    up = dict(close)
    up[("loo", "genus", "reps index")] = entry(0.995)
    assert "No rank from phylum to genus" in vs.reps_baseline_md(up, 100)
    # a drop of 1.5 points at genus is a failure
    down = dict(close)
    down[("loo", "genus", "reps index")] = entry(0.935)
    assert "fit a representatives threshold set" in vs.reps_baseline_md(down, 100)


def test_reps_baseline_rank_without_data_is_not_a_failure():
    keys = [("loo", r, lab) for r in RANKS for lab in ("reps index", "full index, reps as references")]
    t = {k: {"n": 100, "called": 0.9, "precision": 0.95} for k in keys}
    t[("log", "genus", "reps index")] = {"n": 0, "called": None, "precision": None}
    t[("log", "genus", "full index, reps as references")] = {"n": 0, "called": None, "precision": None}
    assert "No rank from phylum to genus" in vs.reps_baseline_md(t, 100)


def test_reps_baseline_ignores_species_for_the_rule():
    keys = [("loo", r, lab) for r in RANKS for lab in ("reps index", "full index, reps as references")]
    t = {k: {"n": 100, "called": 0.9, "precision": 0.95} for k in keys}
    t[("loo", "species", "reps index")] = {"n": 100, "called": 0.9, "precision": 0.80}
    assert "No rank from phylum to genus" in vs.reps_baseline_md(t, 100)


def test_genus_macro_does_not_divide_by_zero_without_calls():
    truth = {"d1": truth_row("d1", "G1")}
    results = {"d1": result_row({})}
    s = vs.genus_stats(results, truth)["phylum"]
    assert s["headline"] is None and s["genus_weighted"] is None


def test_same_complex_species_call_is_right_at_complex_level():
    # #290: F. falciforme for F. solani (both FSSC) is not an error; another species is; genus rank is never relaxed
    cx = {"Fusarium solani": "FSSC", "Fusarium falciforme": "FSSC", "Rhizopus arrhizus": "RAC", "Rhizopus delemar": "RAC"}
    truth = {"a": truth_row("a", "Fusarium", "Fusarium solani"), "b": truth_row("b", "Rhizopus", "Rhizopus delemar"),
             "c": truth_row("c", "Fusarium", "Fusarium solani"), "d": truth_row("d", "Fusarium", "Fusarium oxysporum")}
    results = {"a": result_row({"genus": "Fusarium", "species": "Fusarium falciforme"}),
               "b": result_row({"genus": "Rhizopus", "species": "Rhizopus arrhizus"}),
               "c": result_row({"genus": "Fusarium", "species": "Fusarium solani"}),
               "d": result_row({"genus": "Fusarium", "species": "Fusarium solani"})}       # different complex: wrong
    s = vs.genus_stats(results, truth, cx)["species"]
    assert s["headline"] == pytest.approx(3 / 4) and s["complex_level"] == 2
    assert vs.genus_stats(results, truth)["species"]["headline"] == pytest.approx(1 / 4)  # without the table
    assert vs.score("Fusarium falciforme", "Fusarium solani", "genus", cx) == "wrong"     # species rank only
    assert vs.score("X y", "Fusarium solani", "species", cx) == "wrong"                     # unknown call
    assert "2 of the calls are right at complex level only" in vs.genus_md(vs.genus_stats(results, truth, cx))
    ex = vs.exclusion_stats(results, results, truth, set(), {}, cx)["species"]
    assert ex["prec_after"] == pytest.approx(3 / 4) and ex["complex_after"] == 2
