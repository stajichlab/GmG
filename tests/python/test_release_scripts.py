"""Fixture tests for two scripts on the release path (#232): normalize_taxonomy.py and pick_reps.py.

Both run as programs (as the release steps call them) on a few hand-written rows; no data, no network.
"""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
META_HEAD = ["id", "taxid", "phylum", "class", "order", "family", "genus", "species"]


def run(script, *args):
    r = subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / script), *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r


def write_tsv(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def dmp(path, rows):
    path.write_text("".join("\t|\t".join(map(str, r)) + "\t|\n" for r in rows))


def taxdump(d):
    """1 root > 10 Ascomycota (phylum) > 20 Eurotiomycetes (class) > 30 Eurotiales (order) > 40 Aspergillaceae (family)
    > 50 Aspergillus (genus) > 60 Aspergillus fumigatus (species); 61 was merged into 60; 99 was deleted."""
    d.mkdir()
    nodes = [(1, 1, "no rank"), (10, 1, "phylum"), (20, 10, "class"), (30, 20, "order"), (40, 30, "family"),
             (50, 40, "genus"), (60, 50, "species")]
    dmp(d / "nodes.dmp", [(t, p, r, "", "") for t, p, r in nodes])
    names = {1: "root", 10: "Ascomycota", 20: "Eurotiomycetes", 30: "Eurotiales", 40: "Aspergillaceae", 50: "Aspergillus",
             60: "Aspergillus fumigatus"}
    dmp(d / "names.dmp", [(t, n, "", "scientific name") for t, n in names.items()] + [(60, "A. fumigatus", "", "synonym")])
    dmp(d / "merged.dmp", [(61, 60)])
    (d / "delnodes.dmp").write_text("99\t|\n")
    return d


def test_normalize_taxonomy_follows_merges_and_keeps_bfd_labels_for_dead_taxids(tmp_path):
    meta = write_tsv(tmp_path / "meta.tsv", META_HEAD, [
        ["ok", 60, "Asco", "Euro", "", "", "Aspergillus", "Aspergillus fumigatus"],
        ["mg", 61, "", "", "", "", "", "Aspergillus fumigatus old"],
        ["del", 99, "P", "C", "O", "F", "G", "G s"],
        ["unk", 12345, "P", "C", "O", "F", "G", "G u"],
        ["none", "", "P", "C", "O", "F", "G", "G n"],
    ])
    clusters = write_tsv(tmp_path / "clusters.tsv", ["id", "cluster"], [["ok", "c1"]])
    out, report = tmp_path / "out.tsv", tmp_path / "report.md"
    run("normalize_taxonomy.py", meta, taxdump(tmp_path / "taxdump"), out, "--report", report, "--clusters", clusters)
    rows = {r["id"]: r for r in csv.DictReader(open(out), delimiter="\t")}
    assert [rows[i]["taxid_status"] for i in ["ok", "mg", "del", "unk", "none"]] == ["ok", "merged", "deleted", "unknown", "no_taxid"]
    lineage = ["Ascomycota", "Eurotiomycetes", "Eurotiales", "Aspergillaceae", "Aspergillus", "Aspergillus fumigatus"]
    for i in ["ok", "mg"]:  # the NCBI lineage, with its taxids; the BFD string is kept as `label`
        assert [rows[i][k] for k in META_HEAD[2:]] == lineage
        assert [rows[i][f"{k}_taxid"] for k in META_HEAD[2:]] == ["10", "20", "30", "40", "50", "60"]
    assert rows["mg"]["label"] == "Aspergillus fumigatus old"
    assert [rows["del"][k] for k in META_HEAD[2:]] == ["P", "C", "O", "F", "G", "G s"]  # BFD labels kept, taxids 0
    assert rows["del"]["species_taxid"] == "0"
    assert rows["ok"]["cluster"] == "c1" and rows["mg"]["cluster"] == ""
    assert "5 genomes" in report.read_text()


def test_pick_reps_orders_by_busco_then_n50_then_id_and_keeps_genomes_without_a_species(tmp_path):
    import duckdb

    tables = tmp_path / "tables"
    tables.mkdir()
    con = duckdb.connect()
    # A1 and A2 tie on BUSCO, A2 has the higher N50; A3 has no BUSCO row (-1, ranked last); B1 and B2 tie on both (id decides)
    con.execute("create table s as select * from (values ('A1', 1000), ('A2', 5000), ('A3', 9000), ('B1', 10), ('B2', 10), ('N1', 1)) t(ASMID, N50_bp)")
    con.execute("create table b as select * from (values ('A1', 99.0), ('A2', 99.0), ('B1', 50.0), ('B2', 50.0)) t(ASMID, complete_pct)")
    con.execute(f"copy s to '{tables / 'asm_stats.parquet'}' (format parquet)")
    con.execute(f"copy b to '{tables / 'busco_genome.parquet'}' (format parquet)")
    meta = write_tsv(tmp_path / "meta.tsv", META_HEAD, [
        ["A3", 1, "", "", "", "", "", "Sp a"], ["A1", 1, "", "", "", "", "", "Sp a"], ["A2", 1, "", "", "", "", "", "Sp a"],
        ["B2", 2, "", "", "", "", "", "Sp b"], ["B1", 2, "", "", "", "", "", "Sp b"],
        ["N1", 3, "", "", "", "", "", ""], ["N2", 3, "", "", "", "", "", ""],
    ])
    out = tmp_path / "bfd"
    r = run("pick_reps.py", meta, tables, out, 1, 2)
    assert (tmp_path / "bfd.order.txt").read_text().split() == ["A2", "A1", "B1", "B2", "A3", "N1", "N2"]
    assert (tmp_path / "bfd.reps1.txt").read_text().split() == ["A2", "B1", "N1", "N2"]  # a genome with no species is kept
    assert (tmp_path / "bfd.reps2.txt").read_text().split() == ["A1", "A2", "B1", "B2", "N1", "N2"]
    reps1 = list(csv.reader(open(tmp_path / "bfd.meta_reps1.tsv"), delimiter="\t"))
    assert reps1[0] == META_HEAD and [x[0] for x in reps1[1:]] == ["A2", "B1", "N1", "N2"]
    assert "K=1: 4 reference genomes for 4 species (no quality row: 1)" in r.stdout
