"""reference_gate.py (#303): PopSeq suppression and NCBI's atypical flag keep genomes out of index builds."""
import csv
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "reference_gate.py"


def _gz(path, header, rows):
    with gzip.open(path, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def _setup(tmp_path, atypical_col=True):
    meta = tmp_path / "meta.tsv"
    meta.write_text("id\ttaxid\tphylum\tclass\torder\tfamily\tgenus\tspecies\n" + "".join(
        f"{i}\t1\tA\tB\tC\tD\tFakeus\t{sp}\n" for i, sp in [
            ("GCA_000000001.1_asm", "Fakeus alphus"),     # clean
            ("GCA_000000002.1_asm", "Fakeus alphus"),     # suppressed submitter
            ("GCA_000000003.1_asm", "Fakeus betus"),      # atypical: contaminated -> drop; betus loses its only genome
            ("GCA_000000004.1_asm", "Fakeus gammus"),     # atypical: partial -> keep
            ("GCA_000000005.1_asm", "Fakeus gammus"),     # atypical: a warning not in the policy -> drop, reported
            ("GCA_000000006.1_asm", "Fakeus deltus"),     # not in PopSeq -> kept, reported
            ("GCA_000000007.1_asm", "Fakeus alphus"),     # manual exclusion
        ]))
    hdr = ["assembly_accession", "asm_submitter", "study_accession"] + (["is_atypical", "atypical_warnings"] if atypical_col else [])
    rows = [["GCA_000000001.1", "Good", "P1", "false", ""], ["GCA_000000002.1", "Bad", "P2", "false", ""],
            ["GCA_000000003.1", "Good", "P1", "true", "contaminated"], ["GCA_000000004.1", "Good", "P1", "true", "partial"],
            ["GCA_000000005.1", "Good", "P1", "true", "something new"], ["GCA_000000007.1", "Good", "P1", "false", ""]]
    _gz(tmp_path / "asm.csv.gz", hdr, [r[:len(hdr)] for r in rows])
    _gz(tmp_path / "sup.csv.gz", ["assembly_accession", "rule_ids", "reasons"], [["GCA_000000002.1", "bad_submitter", "mislabelled"]])
    (tmp_path / "policy.tsv").write_text("warning\taction\tdecided\ncontaminated\tdrop\tx\npartial\tkeep\tx\n")
    (tmp_path / "manual.txt").write_text("GCA_000000007.1_asm\n")
    return meta


def _run(tmp_path, meta):
    return subprocess.run([sys.executable, str(SCRIPT), str(meta), str(tmp_path / "asm.csv.gz"), str(tmp_path / "sup.csv.gz"),
                           str(tmp_path / "ex.txt"), "--manual", str(tmp_path / "manual.txt"), "--policy", str(tmp_path / "policy.tsv"),
                           "--out-auto", str(tmp_path / "auto.txt"), "--report", str(tmp_path / "r.md")], capture_output=True, text=True)


def test_gate_excludes_suppressed_atypical_and_manual(tmp_path):
    r = _run(tmp_path, _setup(tmp_path))
    assert r.returncode == 0, r.stderr
    ex = (tmp_path / "ex.txt").read_text().split()
    assert ex == ["GCA_000000002.1_asm", "GCA_000000003.1_asm", "GCA_000000005.1_asm", "GCA_000000007.1_asm"]
    assert (tmp_path / "auto.txt").read_text().split() == ["GCA_000000002.1_asm", "GCA_000000003.1_asm", "GCA_000000005.1_asm"]
    rep = (tmp_path / "r.md").read_text()
    assert "something new (1)" in rep and "something new" in r.stderr     # unknown warning dropped and reported
    assert "*Fakeus betus*" in rep                                        # lost its only genome
    assert "Genomes not in PopSeq: 1" in rep                              # GCA_6 kept, reported
    assert "| atypical kept: partial | 1 |" in rep


def test_gate_refuses_a_table_without_the_atypical_flag(tmp_path):
    r = _run(tmp_path, _setup(tmp_path, atypical_col=False))
    assert r.returncode == 2
    assert "no is_atypical column" in r.stderr
    assert not (tmp_path / "ex.txt").exists()


def test_committed_policy_is_valid():
    sys.path.insert(0, str(ROOT / "scripts"))
    import reference_gate
    pol = reference_gate.read_policy(ROOT / "data" / "reference_gate_policy.tsv")
    assert pol["contaminated"] == "drop" and pol["partial"] == "keep"
