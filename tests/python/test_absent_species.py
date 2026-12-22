"""Fixture test for scripts/release_checks/absent_species.py (#226).

Small invented metadata and pair table: pair selection (one pair per phylum, hybrids and uncultured labels skipped, the
absent species is the one with fewer genomes), the sample sheet (control only when the relative has two genomes) and the
score (false species calls and control sensitivity from a results.tsv). No data, no network.
"""
import csv
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "release_checks" / "absent_species.py"


def load_module():
    spec = importlib.util.spec_from_file_location("absent_species", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MOD = load_module()

META = {
    # Ascomycota: two genomes of A (Alpha one) and one of B (Beta one) at ANI 99.0; B has the most genomes -> A is absent
    "A1": {"id": "A1", "phylum": "Ascomycota", "species": "Alpha one"},
    "A2": {"id": "A2", "phylum": "Ascomycota", "species": "Alpha one"},
    "B1": {"id": "B1", "phylum": "Ascomycota", "species": "Beta two"},
    "B2": {"id": "B2", "phylum": "Ascomycota", "species": "Beta two"},
    "B3": {"id": "B3", "phylum": "Ascomycota", "species": "Beta two"},
    # Basidiomycota: a hybrid label, must be skipped even at the best ANI
    "H1": {"id": "H1", "phylum": "Basidiomycota", "species": "Hybrid x Other"},
    "H2": {"id": "H2", "phylum": "Basidiomycota", "species": "Other sp"},
    # Basidiomycota: a clean pair at ANI 98.5, the only usable one there
    "C1": {"id": "C1", "phylum": "Basidiomycota", "species": "Gamma three"},
    "C2": {"id": "C2", "phylum": "Basidiomycota", "species": "Delta four"},
    # Kickxellomycota: ANI outside the window
    "K1": {"id": "K1", "phylum": "Kickxellomycota", "species": "Kappa five"},
    "K2": {"id": "K2", "phylum": "Kickxellomycota", "species": "Lambda six"},
}

PAIRS = {
    ("A1", "B1"): 99.0,
    ("A2", "B2"): 98.9,  # a second A-B pair: the one closer to the target wins
    ("H1", "H2"): 99.2,  # hybrid label: skipped
    ("C1", "C2"): 98.5,
    ("K1", "K2"): 96.0,  # below the window
    ("A1", "A2"): 99.5,  # same species: skipped
}


def test_pick_one_pair_per_phylum_with_fewest_genomes_absent():
    rows = MOD.pick(META, PAIRS, lo=98.0, hi=99.7, target=99.0)
    by_phylum = {r["phylum"]: r for r in rows}
    assert set(by_phylum) == {"Ascomycota", "Basidiomycota"}  # Kickxellomycota is outside the window
    asco = by_phylum["Ascomycota"]
    # both pairs have ANI within the window; 99.0 is closer to the target than 98.9
    assert asco["absent_genome"] == "A1" and asco["relative_genome"] == "B1"
    assert asco["absent_species"] == "Alpha one" and asco["relative_species"] == "Beta two"
    # Alpha has 2 genomes, Beta has 3: Alpha is the absent species
    assert (asco["n_genomes_absent"], asco["n_genomes_relative"]) == (2, 3)
    assert by_phylum["Basidiomycota"]["absent_species"] == "Gamma three"


def test_clean_label_rejects_hybrids_placeholders_and_uncultured():
    assert MOD.clean_label("Saccharomyces uvarum")
    assert not MOD.clean_label("Saccharomyces eubayanus x Saccharomyces uvarum")
    assert not MOD.clean_label("uncultured Malassezia")
    assert not MOD.clean_label("Coemansia sp.")
    assert not MOD.clean_label("")


def test_read_pairs_takes_skani_columns_and_basenames(tmp_path):
    fn = tmp_path / "c_x.tsv"
    with open(fn, "w") as f:
        f.write("Ref_file\tQuery_file\tANI\n")
        f.write("/data/A1.fa.gz\t/data/B1.fa.gz\t99.01\n")
        f.write("/data/A1.fa.gz\t/data/A1.fa.gz\t100.0\n")  # self pair: ignored
    pairs = MOD.read_pairs([str(tmp_path / "*.tsv")])
    assert pairs == {("A1", "B1"): 99.01}


def test_sheet_has_control_only_when_relative_has_two_genomes():
    rows = [
        {"phylum": "Ascomycota", "absent_species": "Alpha one", "relative_species": "Beta two",
         "absent_genome": "A1", "relative_genome": "B1", "n_genomes_absent": "2", "n_genomes_relative": "3"},
        {"phylum": "Basidiomycota", "absent_species": "Gamma three", "relative_species": "Delta four",
         "absent_genome": "C1", "relative_genome": "C2", "n_genomes_absent": "1", "n_genomes_relative": "1"},
    ]
    sheet = MOD.sheet_rows(rows, "/genomes", "/reads", [5.0, 20.0])
    ids = [r["id"] for r in sheet]
    assert len(sheet) == 6  # 2 absent sets for Ascomycota x2 controls, 2 absent for Basidiomycota; no control there
    assert sum(r["role"] == "ctl" for r in sheet) == 2
    absent = [r for r in sheet if r["role"] == "abs"]
    assert all(r["level"] == "species" for r in absent)
    assert {r["expected"] for r in absent if r["phylum"] == "Ascomycota"} == {"Alpha one"}
    ctl = [r for r in sheet if r["role"] == "ctl"]
    assert all(r["level"] == "self" and r["expected"] == "Beta two" for r in ctl)
    assert len(set(ids)) == len(ids)


def test_score_counts_false_species_calls_and_control_sensitivity(tmp_path):
    sheet = MOD.sheet_rows(
        [{"phylum": "Ascomycota", "absent_species": "Alpha one", "relative_species": "Beta two",
          "absent_genome": "A1", "relative_genome": "B1", "n_genomes_absent": "2", "n_genomes_relative": "3"}],
        "/genomes", "/reads", [5.0])
    sheet_fn = tmp_path / "sheet.tsv"
    MOD.write_tsv(sheet_fn, ["id", "path", "expected", "ref", "level", "role", "phylum", "source_genome", "coverage",
                             "relative_species"], sheet)
    with open(sheet_fn) as f:
        sheet_rows_read = list(csv.DictReader(f, delimiter="\t"))
    abs_id = next(r["id"] for r in sheet_rows_read if r["role"] == "abs")
    ctl_id = next(r["id"] for r in sheet_rows_read if r["role"] == "ctl")
    run = tmp_path / "run_0.9938"
    run.mkdir()
    with open(run / "results.tsv", "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["query_id", "call_species", "call_genus", "withheld_species"])
        w.writerow([abs_id, "Beta two", "Beta", ""])  # false species call, named as the relative
        w.writerow([ctl_id, "Beta two", "Beta", ""])  # control correct
    table = MOD.score([("0.9938", str(run))], sheet_rows_read)
    first = table.splitlines()[2]
    assert first.startswith("| 0.9938 | 1 | 1 (100.0%) | 1 | 1 | 1 | 1 (100.0%) |"), first


def test_score_with_no_species_call_is_zero_false(tmp_path):
    sheet = [{"id": "abs_x", "expected": "Alpha one", "role": "abs", "relative_species": "Beta two"}]
    run = tmp_path / "run"
    run.mkdir()
    with open(run / "results.tsv", "w") as f:
        f.write("query_id\tcall_species\tcall_genus\n")
        f.write("abs_x\t\tBeta\n")
    table = MOD.score([("0.99", str(run))], sheet)
    assert table.splitlines()[2].startswith("| 0.99 | 1 | 0 (0.0%) | 0 | 1 |"), table


def test_thresholds_change_only_the_species_cutoff(tmp_path):
    base = Path(ROOT / "data" / "thresholds" / "bfd_s10000.known.json")
    out = tmp_path / "th.json"
    MOD.main(["thresholds", "--base", str(base), "--cutoff", "0.985", "-o", str(out)])
    import json
    new = json.loads(out.read_text())
    old = json.loads(base.read_text())
    assert new["min_ani"][5] == 0.985
    assert new["min_ani"][:5] == old["min_ani"][:5]
    assert new.get("max_ref_bp") == old.get("max_ref_bp")  # the cap key is not in every shipped file version
