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
    assert "Not in PopSeq at all (1)" in rep                              # GCA_6 kept, reported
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
    assert pol["contaminated"] == pol["unverified source organism"] == pol["chimeric"] == "drop"
    assert pol["genome length too large"] == pol["partial"] == "drop_unless_last"
    assert pol["hybrid"] == "drop_no_rescue"


def test_hybrid_is_never_a_rescue_candidate_nor_rescued():
    meta = [("GCA_000000001.1", "A x", "A")]
    pol = dict(POL, hybrid="drop_no_rescue")
    resc = {"GCA_000000001.1": {"id": "GCA_000000001.1", "verdict": "keep", "reason": "genus call A"}}
    g = _g(meta, [("GCA_000000001.1", "true", "hybrid")], pol, resc)
    assert g["candidates"] == [] and "GCA_000000001.1" in g["excluded"] and not g["marks"]


def _g(meta, popseq, policy, rescued=None, suppressed=None):
    sys.path.insert(0, str(ROOT / "scripts"))
    import reference_gate as rg
    rows = {a: {"assembly_accession": a, "is_atypical": t, "atypical_warnings": w} for a, t, w in popseq}
    return rg.gate(meta, rows, suppressed or {}, policy, set(), rescued)


POL = {"contaminated": "drop", "unverified source organism": "drop", "genome length too large": "drop_unless_last",
       "fragmented assembly": "drop_unless_last"}


def test_refseq_twin_and_version_differs_are_matched():
    # 2027-01-01: 700 of the 705 "not in PopSeq" BFD genomes were GCF_ copies of PopSeq's GCA_ rows
    meta = [("GCF_000000001.1_asm", "A a", "A"), ("GCF_000000002.2_asm", "A a", "A"), ("GCA_000000003.1_asm", "A a", "A"),
            ("GCF_000000009.1_asm", "A a", "A")]
    g = _g(meta, [("GCA_000000001.1", "false", ""), ("GCA_000000002.1", "true", "contaminated"),
                  ("GCA_000000003.3", "false", "")], POL)
    st = g["stats"]
    assert st["matched: refseq_twin"] == 1 and st["matched: version_differs"] == 2
    assert g["version_differs"] == ["GCF_000000002.2_asm", "GCA_000000003.1_asm"]
    assert "GCF_000000002.2_asm" in g["excluded"]                 # PopSeq's version is atypical: contaminated
    assert g["missing"] == ["GCF_000000009.1_asm"]


def test_assembly_warning_keeps_the_last_genome_identity_warning_does_not():
    meta = [("GCA_000000001.1", "A big", "A"), ("GCA_000000002.1", "A big", "A"),   # both too large: keep one
            ("GCA_000000003.1", "A ok", "A"), ("GCA_000000004.1", "A ok", "A"),     # one clean: the large one goes
            ("GCA_000000005.1", "A odd", "A")]                                        # only genome, unverified: dropped
    g = _g(meta, [("GCA_000000001.1", "true", "genome length too large; fragmented assembly"),
                  ("GCA_000000002.1", "true", "genome length too large"),
                  ("GCA_000000003.1", "false", ""), ("GCA_000000004.1", "true", "genome length too large"),
                  ("GCA_000000005.1", "true", "unverified source organism")], POL)
    assert set(g["marks"]) == {"GCA_000000002.1"}                  # fewest warnings of A big
    assert set(g["excluded"]) == {"GCA_000000001.1", "GCA_000000004.1", "GCA_000000005.1"}
    assert [c[0] for c in g["candidates"]] == ["GCA_000000005.1"]


def test_rescued_identity_genome_is_kept_and_marked():
    meta = [("GCA_000000005.1", "A odd", "A"), ("GCA_000000006.1", "B x", "B")]
    pop = [("GCA_000000005.1", "true", "unverified source organism"), ("GCA_000000006.1", "true", "contaminated")]
    resc = {"GCA_000000005.1": {"id": "GCA_000000005.1", "verdict": "keep", "reason": "genus call A"},
            "GCA_000000006.1": {"id": "GCA_000000006.1", "verdict": "drop", "reason": "genus call C"}}
    g = _g(meta, pop, POL, resc)
    assert "GCA_000000005.1" in g["marks"] and "GCA_000000005.1" not in g["excluded"]
    assert g["excluded"]["GCA_000000006.1"] == ["atypical: contaminated (rescue: genus call C)"]
    assert len(g["candidates"]) == 2                                # candidates do not depend on the verdicts
