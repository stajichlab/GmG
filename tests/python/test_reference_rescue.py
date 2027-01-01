"""reference_rescue.py (#303): a doubtful-identity last genome is kept only when GmG's genus call matches its label."""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import reference_rescue as rr  # noqa: E402


def _c(w="unverified source organism", g="Aus"):
    return {"id": "x", "species": f"{g} bus", "genus": g, "warnings": w}


def test_verdict_rules():
    assert rr.verdict(_c(), {"call_genus": "Aus", "qc_flags": ""})[0] == "keep"
    v, why, prop = rr.verdict(_c(), {"call_genus": "Cus", "qc_flags": ""})
    assert v == "drop" and prop == "suppress" and "label Aus" in why
    assert rr.verdict(_c(), {"call_genus": "Cus"}, None, {"Aus": "F1", "Cus": "F1"})[2] == "relabel"   # a genus split
    assert rr.verdict(_c(g=""), {"call_genus": "Cus"}) == ("drop", rr.verdict(_c(g=""), {"call_genus": "Cus"})[1], "")
    assert "the label has no genus" in rr.verdict(_c(g=""), {"call_genus": "Cus"})[1]
    assert rr.verdict(_c(), {"call_genus": "", "withheld": "genus: ani_below_cutoff"})[0] == "drop"
    assert rr.verdict(_c(), None)[0] == "drop"
    # contaminated: a matching genus is not enough when a mixture is flagged
    assert rr.verdict(_c("contaminated"), {"call_genus": "Aus", "qc_flags": "mixture_suspected"})[0] == "drop"
    assert rr.verdict(_c("unverified source organism"), {"call_genus": "Aus", "qc_flags": "mixture_suspected"})[0] == "keep"
    assert "0 other genomes of Aus" in rr.verdict(_c(), {"call_genus": ""}, 0)[1]


def test_sheet_and_verdict_end_to_end(tmp_path):
    (tmp_path / "g").mkdir()
    (tmp_path / "g" / "GCA_1.1_a.fa.gz").write_bytes(b"x")
    cand = tmp_path / "cand.tsv"
    cand.write_text("id\tspecies\tgenus\twarnings\nGCA_1.1_a\tAus bus\tAus\tcontaminated\nGCA_2.1_b\tCus dus\tCus\tchimeric\n")
    r = subprocess.run([sys.executable, str(ROOT / "scripts/reference_rescue.py"), "sheet", str(cand), str(tmp_path / "s.tsv"),
                        "--genomes", str(tmp_path / "g")], capture_output=True, text=True)
    assert r.returncode == 0 and "1 without a genome file" in r.stderr
    assert (tmp_path / "s.tsv").read_text().splitlines()[1].split("\t")[2] == "GCA_1.1_a"
    res = tmp_path / "results.tsv"
    res.write_text("query_id\tstatus\tcall_genus\ttop_hit\ttop_hit_species\tani\tqc_flags\twithheld\tsecond_taxon\n"
                   "GCA_1.1_a\tok\tAus\tGCA_9.1\tAus cus\t0.95\t\t\t\n")
    r = subprocess.run([sys.executable, str(ROOT / "scripts/reference_rescue.py"), "verdict", str(cand), str(res),
                        str(tmp_path / "out.tsv"), "--decided", "2027-01-01"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(tmp_path / "out.tsv"), delimiter="\t"))
    assert [(x["id"], x["verdict"]) for x in rows] == [("GCA_1.1_a", "keep"), ("GCA_2.1_b", "drop")]
    assert rows[0]["decided"] == "2027-01-01" and rows[1]["reason"].startswith("no result")
