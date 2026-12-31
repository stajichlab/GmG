"""relabel_post_freeze.py: rebuild a post-freeze truth table's lineage for the same genomes (issue #290).

Uses the invented taxa of tests/python/fixtures/rankedlineage/ (genus Fakeus, taxids 9000xx).
"""
import csv
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests" / "python" / "fixtures" / "rankedlineage"
SCRIPT = ROOT / "analysis" / "gmg_validation" / "relabel_post_freeze.py"

COLS = ["id", "taxid", "phylum", "class", "order", "family", "genus", "species", "species_in_bfd", "genus_in_bfd",
        "release", "level", "n50", "total_len"]
LIN = ["Fakeomycota", "Fakeomycetes", "Fakeales", "Fakeaceae", "Fakeus"]


def _gz_csv(path, header, rows):
    with gzip.open(path, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def test_relabel_end_to_end(tmp_path):
    tax = tmp_path / "tax"
    tax.mkdir()
    shutil.copy(FIX / "rankedlineage.dmp", tax)
    shutil.copy(FIX / "nodes.dmp", tax)
    # old table as select_post_freeze.py wrote it before #247: species blank for species-rank taxids
    old = [
        ["GCA_900000001.1", "900001", *LIN, "", "False", "True", "2025-06-01", "Contig", "50000", "30000000"],   # species-rank
        ["GCA_900000002.1", "900002", *LIN, "Fakeus alphus", "True", "True", "2025-06-01", "Scaffold", "1", "2"],  # strain
        ["GCA_900000005.1", "900005", *LIN, "", "False", "True", "2025-07-01", "Contig", "3", "4"],               # sp. placeholder
        ["GCA_900000007.1", "900005", *LIN, "", "False", "True", "2025-07-01", "Contig", "5", "6"],               # PopSeq: new taxid
        ["GCA_900000008.1", "900001", *LIN, "", "False", "True", "2025-07-01", "Contig", "7", "8"],               # curated
        ["GCA_900000009.1", "900006", *LIN, "", "False", "True", "2025-07-01", "Contig", "9", "10"],              # not in PopSeq
    ]
    old_path = tmp_path / "old.tsv"
    pd.DataFrame(old, columns=COLS).to_csv(old_path, sep="\t", index=False)
    _gz_csv(tmp_path / "asm.csv.gz", ["assembly_accession", "tax_id", "species_name"],
            [["GCA_900000001.1", "900001", "Fakeus alphus"], ["GCA_900000002.1", "900002", "Fakeus alphus"],
             ["GCA_900000005.1", "900005", "Fakeus sp. ABC12"], ["GCA_900000007.1", "900006", "Fakeus betus"],
             ["GCA_900000008.1", "900001", "Fakeus alphus"]])
    _gz_csv(tmp_path / "labels.csv.gz", ["assembly_accession", "curated_species", "curated_note"],
            [["GCA_900000008.1", "Fakeus betus", "ANI to type"], ["GCA_900000001.1", "", ""],
             ["GCA_900000005.1", "Fakeus sp. Z", "placeholder: ignored"]])
    bfd = tmp_path / "bfd_meta.tsv"
    pd.DataFrame([("GCA_000000001.1", "1", "x", "x", "x", "x", "Fakeus", "Fakeus alphus")],
                 columns=["id", "taxid", "phylum", "class", "order", "family", "genus", "species"]
                 ).to_csv(bfd, sep="\t", index=False)
    out, rep = tmp_path / "new.tsv", tmp_path / "report.md"
    r = subprocess.run([sys.executable, str(SCRIPT), str(old_path), str(tmp_path / "asm.csv.gz"), str(tax), str(bfd),
                        str(out), "--curated", str(tmp_path / "labels.csv.gz"), "--report", str(rep)],
                       capture_output=True, text=True, check=True)
    m = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False).set_index("id")
    assert list(m.reset_index().columns) == COLS
    assert len(m) == 6
    # species-rank taxid gets its species, and is now a known species
    assert m.loc["GCA_900000001.1", "species"] == "Fakeus alphus"
    assert m.loc["GCA_900000001.1", "species_in_bfd"] == "True"
    # quality columns are kept from the old table
    assert m.loc["GCA_900000001.1", ["release", "level", "n50", "total_len"]].tolist() == ["2025-06-01", "Contig", "50000", "30000000"]
    assert m.loc["GCA_900000002.1", "species"] == "Fakeus alphus"
    # placeholder stays blank; a placeholder curated name is ignored
    assert m.loc["GCA_900000005.1", "species"] == ""
    # taxid from PopSeq
    assert m.loc["GCA_900000007.1", "taxid"] == "900006"
    assert m.loc["GCA_900000007.1", "species"] == "Fakeus betus"
    assert m.loc["GCA_900000007.1", "species_in_bfd"] == "False"
    # curated species wins over the NCBI lineage
    assert m.loc["GCA_900000008.1", "species"] == "Fakeus betus"
    assert m.loc["GCA_900000008.1", "genus"] == "Fakeus"
    # a genome PopSeq lacks keeps its taxid and is relabelled from the taxdump
    assert m.loc["GCA_900000009.1", "taxid"] == "900006"
    assert m.loc["GCA_900000009.1", "species"] == "Fakeus betus"
    text = rep.read_text()
    assert "species named, after | 5" in text and "species named, before | 1" in text
    assert "not in PopSeq, old taxid kept | 1" in text and "taxid changed | 1" in text
    assert "| GCA_900000008.1 | curated species | Fakeus alphus | Fakeus betus |" in text
    assert "'genomes': 6" in r.stdout


def test_relabel_drops_suppressed(tmp_path):
    sys.path.insert(0, str(ROOT / "analysis" / "gmg_validation"))
    import relabel_post_freeze as rp
    old = [dict(zip(COLS, ["GCA_900000001.1", "900001", *LIN, "", "False", "True", "r", "l", "1", "2"])),
           dict(zip(COLS, ["GCA_900000002.1", "900001", *LIN, "", "False", "True", "r", "l", "1", "2"]))]
    lin = {"900001": {"species": "Fakeus alphus", "genus": "Fakeus", "family": "Fakeaceae", "order": "Fakeales",
                      "cls": "Fakeomycetes", "phylum": "Fakeomycota"}}
    rows, st, ch = rp.relabel(old, {}, lin, {}, set(), set(), {"GCA_900000002.1"})
    assert [r["id"] for r in rows] == ["GCA_900000001.1"]
    assert st["dropped: suppressed by PopSeq"] == 1 and st["genomes, before"] == 2
