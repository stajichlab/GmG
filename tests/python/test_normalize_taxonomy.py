"""scripts/normalize_taxonomy.py: lineages from NCBI taxids, and PopSeq curated species (--curated)."""
import csv
import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/normalize_taxonomy.py"

# taxid, parent, rank, scientific name
NODES = [(1, 1, "no rank", "root"), (10, 1, "phylum", "Ascomycota"), (11, 10, "class", "Sordariomycetes"),
         (12, 11, "order", "Hypocreales"), (13, 12, "family", "Nectriaceae"), (20, 13, "genus", "Fusarium"),
         (21, 13, "genus", "Neocosmospora"), (100, 20, "species", "Fusarium oxysporum"),
         (101, 20, "species", "Fusarium commune"), (102, 21, "species", "Neocosmospora solani")]
SYNONYMS = [(102, "Fusarium solani")]


def taxdump(d: Path):
    d.mkdir()
    (d / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\n" for t, p, r, _ in NODES))
    (d / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in NODES)
                                 + "".join(f"{t}\t|\t{n}\t|\t\t|\tsynonym\t|\n" for t, n in SYNONYMS))
    (d / "merged.dmp").write_text("")
    return d


def meta(p: Path):
    cols = ["id", "taxid", "phylum", "class", "order", "family", "genus", "species"]
    rows = [["GCA_000000001.1_a", "100", "Ascomycota", "Sordariomycetes", "Hypocreales", "Nectriaceae", "Fusarium", "Fusarium oxysporum"],
            ["GCA_000000002.1_b", "100", "Ascomycota", "Sordariomycetes", "Hypocreales", "Nectriaceae", "Fusarium", "Fusarium oxysporum"],
            ["GCA_000000003.1_c", "100", "Ascomycota", "Sordariomycetes", "Hypocreales", "Nectriaceae", "Fusarium", "Fusarium oxysporum"],
            ["GCA_000000004.1_d", "100", "Ascomycota", "Sordariomycetes", "Hypocreales", "Nectriaceae", "Fusarium", "Fusarium oxysporum"]]
    p.write_text("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return p


def curated(p: Path):
    rows = [("GCA_000000001.1", "Fusarium commune"),      # scientific name
            ("GCA_000000002.1", "Fusarium solani"),       # synonym: lineage moves to Neocosmospora
            ("GCA_000000003.1", "Fusarium juglandicola"),  # not in NCBI: left as filed
            ("GCA_000000004.1", "")]                       # no curation
    with gzip.open(p, "wt", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["assembly_accession", "source_id", "label_species", "curated_species", "curated_note"])
        for acc, sp in rows:
            w.writerow([acc, "src", "", sp, "note" if sp else ""])
    return p


def run(tmp_path, extra):
    out, rep = tmp_path / "out.tsv", tmp_path / "rep.md"
    subprocess.run([sys.executable, str(SCRIPT), str(meta(tmp_path / "meta.tsv")), str(taxdump(tmp_path / "td")),
                    str(out), "--report", str(rep)] + extra, check=True, capture_output=True)
    return {r["id"][:15]: r for r in csv.DictReader(open(out), delimiter="\t")}, rep.read_text()


def test_without_curation_the_taxid_decides(tmp_path):
    rows, _ = run(tmp_path, [])
    assert {r["species"] for r in rows.values()} == {"Fusarium oxysporum"}
    assert {r["taxid_status"] for r in rows.values()} == {"ok"}


def test_curated_species_replaces_the_taxid_and_lineage(tmp_path):
    rows, rep = run(tmp_path, ["--curated", str(curated(tmp_path / "labels.csv.gz"))])
    a, b, c, d = (rows[f"GCA_00000000{i}.1"] for i in range(1, 5))
    assert (a["species"], a["species_taxid"], a["taxid"], a["taxid_status"]) == ("Fusarium commune", "101", "101", "curated")
    assert a["label"] == "Fusarium oxysporum"          # the filed name is kept
    assert (b["species"], b["genus"], b["taxid_status"]) == ("Neocosmospora solani", "Neocosmospora", "curated")
    assert (c["species"], c["taxid"], c["taxid_status"]) == ("Fusarium oxysporum", "100", "ok")
    assert (d["species"], d["taxid_status"]) == ("Fusarium oxysporum", "ok")
    assert "2 genomes take the NCBI species" in rep and "Fusarium juglandicola x1" in rep
