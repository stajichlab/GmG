"""scripts/release_checks/complex_ani_check.py on a tiny fixture (invented genomes and ANI values)."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("cac", ROOT / "scripts" / "release_checks" / "complex_ani_check.py")
cac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cac)

TABLE = ("species,complex,complex_code,parent_code,collapse,name_source,source_id\n"
         "Fusarium oxysporum,FOSC name,FOSC,,1,fusariumid,x\n"
         "Fusarium nirenbergiae,FOSC name,FOSC,,1,fusariumid,x\n"
         "Fusarium commune,FNSC name,FNSC,,0,fusariumid,x\n"
         "Fusarium solani,FSSC name,FSSC,,0,synonym_rule,x\n")
LABELS = ("genome\tfid_call\tfid_dist\tn_loci_hit\n"
          "o1\tFusarium oxysporum\t0.0\t5\n"
          "o2\tFusarium nirenbergiae\t0.001\t5\n"
          "c1\tFusarium commune\t0.0\t5\n"
          "s1\tFusarium solani\t0.0\t5\n"
          "bad\tFusarium commune\t0.05\t2\n"          # failed marker call: left out
          "tie\tFusarium oxysporum;Fusarium commune\t0.0\t5\n"   # tie across complexes: left out
          "none\t\t\t0\n")


def _write(tmp_path, ani_rows, meta=None):
    (tmp_path / "t.csv").write_text(TABLE)
    (tmp_path / "l.tsv").write_text(LABELS)
    (tmp_path / "a.tsv").write_text("a\tb\tn_a\tn_b\tshared\tani\n" +
                                    "".join(f"{a}\t{b}\t1\t1\t1\t{v}\n" for a, b, v in ani_rows))
    args = [str(tmp_path / x) for x in ("a.tsv", "l.tsv", "t.csv")]
    if meta:
        (tmp_path / "m.tsv").write_text(meta)
        args += ["--index-meta", str(tmp_path / "m.tsv")]
    return args


def test_floor_between_cross_and_link_passes(tmp_path, capsys):
    rows = [("o1", "o2", 0.985), ("o1", "c1", 0.957), ("o1", "s1", 0.88), ("bad", "o1", 0.997), ("tie", "o2", 0.999)]
    assert cac.main(_write(tmp_path, rows) + ["--floor", "0.97"]) == 0
    out = capsys.readouterr().out
    assert "| FOSC | 2 | 2 | 0.9850" in out and "0.9570 (FNSC: o1 - c1)" in out and "PASS" in out
    assert "failed quality filter': 1" in out and "tie across complexes': 1" in out
    assert "| FNSC | 1 | 1 |" in out and "annotation only" in out


def test_a_close_other_complex_or_a_split_complex_fails(tmp_path, capsys):
    rows = [("o1", "o2", 0.985), ("o1", "c1", 0.975)]
    assert cac.main(_write(tmp_path, rows) + ["--floor", "0.97"]) == 1
    assert "FAIL" in capsys.readouterr().out
    rows = [("o1", "o2", 0.96), ("o1", "c1", 0.90)]          # weakest FOSC link below the floor
    assert cac.main(_write(tmp_path, rows) + ["--floor", "0.97"]) == 1
    rows = [("o1", "c1", 0.90)]                               # FOSC species never joined
    assert cac.main(_write(tmp_path, rows) + ["--floor", "0.97"]) == 1
    assert "not joined (2 groups)" in capsys.readouterr().out


def test_default_floor_is_read_from_the_rust_source_and_coverage_list(tmp_path, capsys):
    assert cac.floor_from_source() == 0.97
    meta = ("id\tgenus\tspecies\n" "g1\tFusarium\tFusarium oxysporum\n" "g2\tFusarium\tFusarium newname\n"
            "g3\tFusarium\tFusarium newname\n" "g4\tFusarium\tFusarium sp. X\n" "g6\tFusarium\tFusarium cf. solani\n" "g5\tAspergillus\tAspergillus niger\n")
    assert cac.main(_write(tmp_path, [("o1", "o2", 0.985)], meta)) == 0
    out = capsys.readouterr().out
    assert "floor 0.97" in out
    assert "does not name: 1 (2 genomes)" in out and "- Fusarium newname (2)" in out
    assert "Aspergillus" not in out and "sp. X" not in out and "cf. solani" not in out
