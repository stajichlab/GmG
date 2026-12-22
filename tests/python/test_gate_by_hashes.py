"""Fixture test for scripts/release_checks/gate_by_hashes.py (#227).

Three leave-genus-out rows: two hits to a 2,000-hash reference that are right, and two hits to a 200,000-hash
reference that are chance matches. The script must recover the reference sizes from containment_ref, keep the
fixed gate's calls, and show that a reference-size cap removes the chance matches. No data, no network.
"""
import importlib.util
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "release_checks" / "gate_by_hashes.py"

RANKS = ["phylum", "class", "order", "family", "genus", "species"]


def load_module():
    spec = importlib.util.spec_from_file_location("gate_by_hashes", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def row(qid, qh, top, shared, cr, ani, phylum_vote, phylum_true="Ascomycota"):
    cols = [qid, qh, top, shared, 0.0, f"{cr:.5f}", f"{ani:.5f}", 1]
    for r in RANKS:
        truth = phylum_true if r == "phylum" else "X"
        vote = phylum_vote if r == "phylum" else "X"
        cols += [truth, truth, vote, "1.0000"]
    return cols


HEADER = ["id", "query_hashes", "top_id", "top_shared", "containment_query", "containment_ref", "ani", "n_ref"]
for r in RANKS:
    HEADER += [f"{r}_true", f"{r}_top", f"{r}_vote", f"{r}_cons"]


def write_fixture(path):
    rows = [
        row("q1", 1000, "small", 300, 300 / 2000, 0.90, "Ascomycota"),
        row("q2", 1000, "big", 50, 50 / 200000, 0.80, "Chordata"),
        row("q3", 1000, "big", 40, 40 / 200000, 0.80, "Chordata"),
        row("q4", 1000, "small", 300, 300 / 2000, 0.90, "Ascomycota"),
    ]
    path.write_text("\t".join(HEADER) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def test_reference_size_is_recovered_from_containment(tmp_path):
    mod = load_module()
    df = mod.load([write_fixture(tmp_path / "bench_log.tsv")])
    size = df.set_index("id")["ref_hashes"]
    assert size["q1"] == 2000
    assert size["q2"] == 200000 and size["q3"] == 200000


def test_fixed_gate_calls_all_three_phylum_rows_and_cap_removes_the_chance_hits(tmp_path):
    mod = load_module()
    df = mod.load([write_fixture(tmp_path / "bench_log.tsv")])
    gated = mod.calls(df, "phylum", gated=True)
    assert len(gated) == 4
    assert abs(gated["correct"].mean() - 0.5) < 1e-9  # q1 and q4 right, q2 and q3 wrong

    out = tmp_path / "gate.md"
    subprocess.run([sys.executable, "-I", str(SCRIPT), str(out), str(tmp_path / "bench_log.tsv")], check=True,
                   capture_output=True, text=True)
    text = out.read_text()
    assert "Fixed rule (5 shared hashes, ANI >= 0.7109, consistency >= 0.5): 4 calls, precision 0.500" in text
    # with a cap of 10,000 hashes only the two small-reference calls remain, and both are right
    assert "| 10000 | 2 | 1.000 |" in text


def test_expectation_report_runs_on_the_fixture(tmp_path):
    """gate_expectation.py fits on even rows and scores on odd rows; with four rows the report must still be written."""
    write_fixture(tmp_path / "bench_log.tsv")
    out = tmp_path / "exp.md"
    env = {**__import__("os").environ, "GMG_SCALED": "10000"}
    subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / "release_checks" / "gate_expectation.py"), str(out),
                    str(tmp_path / "bench_log.tsv")], check=True, capture_output=True, text=True, env=env)
    text = out.read_text()
    assert "phylum: fixed gate on the held-out half" in text
    assert "| size cap |" in text
