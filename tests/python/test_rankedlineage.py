"""rankedlineage.dmp parsing for the post-freeze and external truth tables (issue #221).

Fixture: tests/python/fixtures/rankedlineage/ holds invented taxa (taxids 9000xx, genus Fakeus) in NCBI
rankedlineage.dmp / nodes.dmp format: a species-rank taxid, a strain and a variety below species, a genus-rank taxid and
a placeholder 'sp.' species.
"""
import collections
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests" / "python" / "fixtures" / "rankedlineage"

spec = importlib.util.spec_from_file_location("rankedlineage", ROOT / "scripts" / "rankedlineage.py")
rl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rl)


def check_common(lin):
    assert lin["900001"]["species"] == "Fakeus alphus"          # species-rank: name from tax_name
    assert lin["900001"]["genus"] == "Fakeus"
    assert lin["900002"]["species"] == "Fakeus alphus"          # strain: species column
    assert lin["900003"]["species"] == "Fakeus betus"           # variety: species column, not tax_name
    assert lin["900006"]["species"] == "Fakeus betus"
    assert lin["900005"]["species"] == ""                       # 'Fakeus sp. ABC12' is a placeholder
    assert lin["900005"]["genus"] == "Fakeus"
    for t in lin:
        assert lin[t]["phylum"] == "Fakeomycota" and lin[t]["family"] == "Fakeaceae"


def test_with_nodes_dmp():
    st = collections.Counter()
    lin = rl.read_rankedlineage(str(FIX / "rankedlineage.dmp"), str(FIX / "nodes.dmp"), st)
    check_common(lin)
    assert lin["900004"]["genus"] == "Fakeus" and lin["900004"]["species"] == ""  # genus-rank taxid
    assert st == {"species from tax_name": 3, "genus from tax_name": 1, "placeholder species blanked": 1}


def test_without_nodes_dmp_species_fallback():
    st = collections.Counter()
    lin = rl.read_rankedlineage(str(FIX / "rankedlineage.dmp"), None, st)
    check_common(lin)
    assert lin["900004"]["species"] == ""   # genus-rank taxid is never taken as a species
    assert lin["900004"]["genus"] == ""     # its own genus needs nodes.dmp
    assert st["species from tax_name"] == 3


def test_select_post_freeze_end_to_end(tmp_path):
    shutil.copy(FIX / "rankedlineage.dmp", tmp_path)
    shutil.copy(FIX / "nodes.dmp", tmp_path)
    pd.DataFrame([("GCA_000000001.1", "x", "x", "x", "x", "x", "Fakeus", "Fakeus alphus")],
                 columns=["id", "taxid", "phylum", "class", "order", "family", "genus", "species"]
                 ).to_csv(tmp_path / "bfd_meta.tsv", sep="\t", index=False)
    asm = [("GCA_900000001.1", "a", "900001", "2025-06-01", "Contig", "30000000", "50000"),
           ("GCA_900000002.1", "b", "900002", "2025-06-01", "Scaffold", "30000000", "50000"),
           ("GCA_900000004.1", "c", "900004", "2025-06-01", "Contig", "30000000", "50000"),
           ("GCA_900000005.1", "d", "900005", "2025-06-01", "Contig", "30000000", "50000"),
           ("GCA_000000001.2", "e", "900001", "2025-06-01", "Contig", "30000000", "50000")]  # in BFD
    pd.DataFrame(asm, columns=["acc", "name", "taxid", "release", "level", "total_len", "n50"]
                 ).to_csv(tmp_path / "fungi_all.tsv", sep="\t", index=False)
    out = tmp_path / "post_freeze.meta.tsv"
    r = subprocess.run([sys.executable, str(ROOT / "analysis" / "gmg_validation" / "select_post_freeze.py"), str(tmp_path), str(out)],
                       capture_output=True, text=True, check=True)
    assert "selected 4 assemblies" in r.stdout
    m = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False).set_index("taxid")
    assert m.loc["900001", "species"] == "Fakeus alphus" and m.loc["900001", "species_in_bfd"] == "True"
    assert m.loc["900002", "species"] == "Fakeus alphus" and m.loc["900002", "species_in_bfd"] == "True"
    assert m.loc["900004", "species"] == "" and m.loc["900004", "genus"] == "Fakeus"
    assert m.loc["900004", "species_in_bfd"] == "False" and m.loc["900004", "genus_in_bfd"] == "True"
    assert m.loc["900005", "species"] == "" and m.loc["900005", "species_in_bfd"] == "False"


def test_placeholder_and_hybrid_names():
    for name in ["Fakeus sp. ABC12", "Fakeus cf. alphus", "Fakeus aff. betus",
                 "Cryptococcus neoformans x Cryptococcus deneoformans", "Fusarium meridionale x Fusarium asiaticum",
                 "Saccharomyces cerevisiae \u00d7 Saccharomyces kudriavzevii"]:
        assert rl.is_placeholder(name), name
    for name in ["Fakeus alphus", "Saccharomyces pastorianus", "Xylaria x-ray", "Fakeus"]:
        assert not rl.is_placeholder(name), name
