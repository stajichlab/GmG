"""bench/F294_complex_calibration/confirm_labels.py: the ANI check of candidate mislabelled references."""
import importlib.util
from pathlib import Path

SPEC = importlib.util.spec_from_file_location(
    "confirm_labels", Path(__file__).resolve().parents[2] / "bench/F294_complex_calibration/confirm_labels.py")
cl = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(cl)

TABLE = [{"species": "Fusarium oxysporum", "complex_code": "FOSC"},
         {"species": "Fusarium commune", "complex_code": "FNSC"},
         {"species": "Fusarium circinatum", "complex_code": "FFSC"}]


def row(g, ncbi, call, cx, ok="1"):
    return {"id": g, "ncbi_species": ncbi, "fid_call": call, "label_ok": ok, "label_complex": cx}


SHEET = [row("o1", "Fusarium oxysporum", "Fusarium oxysporum", "FOSC"),
         row("n1", "Fusarium commune", "Fusarium commune", "FNSC"),
         row("f1", "Fusarium circinatum", "Fusarium circinatum", "FFSC"),
         row("c1", "Fusarium oxysporum", "Fusarium commune", "FNSC"),     # confirmed
         row("c2", "Fusarium oxysporum", "Fusarium commune", "FNSC"),     # weak
         row("c3", "Fusarium oxysporum", "Fusarium circinatum", "FFSC"),  # contradicted
         row("c4", "Fusarium oxysporum", "Fusarium commune", "FNSC")]     # only near another candidate


def run():
    ani = [("c1", "n1", 0.99), ("c1", "o1", 0.95),
           ("c2", "n1", 0.965), ("c2", "o1", 0.96),
           ("c3", "f1", 0.93), ("c3", "o1", 0.99),
           ("c4", "c1", 0.999), ("c4", "o1", 0.95)]
    return {r["genome"]: r for r in cl.confirm(ani, SHEET, TABLE, ["c1", "c2", "c3", "c4"])}


def test_verdicts():
    out = run()
    assert out["c1"]["verdict"] == "confirmed"
    assert out["c1"]["proposed_curated_species"] == "Fusarium commune"
    assert out["c2"]["verdict"] == "weak" and out["c2"]["proposed_curated_species"] == ""
    assert out["c3"]["verdict"] == "contradicted" and out["c3"]["nearest_complex"] == "FOSC"


def test_a_candidate_is_not_evidence_for_another():
    out = run()
    assert out["c4"]["verdict"] == "no evidence"


def test_ties_propose_no_species():
    sheet = SHEET + [row("c5", "Fusarium oxysporum", "Fusarium commune;Fusarium circinatum", "FNSC")]
    out = cl.confirm([("c5", "n1", 0.99), ("c5", "o1", 0.9)], sheet, TABLE, ["c5"])
    assert out[0]["verdict"] == "confirmed" and out[0]["proposed_curated_species"] == ""
