"""bench/F290_species_close/calib.py: the sheet and the gap table for the margin of species_close_in_complex (#290)."""
import importlib.util
from pathlib import Path

SPEC = importlib.util.spec_from_file_location(
    "species_close_calib", Path(__file__).resolve().parents[2] / "bench/F290_species_close/calib.py")
sc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sc)

TABLE = {"Rhizopus delemar": "RAC", "Rhizopus arrhizus": "RAC", "Fusarium solani": "FSSC",
         "Fusarium falciforme": "FSSC", "Fusarium graminearum": "FGSC", "Fusarium oxysporum": "FOSC",
         "Fusarium nirenbergiae": "FOSC"}


def rec(gid, taxon, vote, close=None, schema=12, flags=(), hits=None, top=1.0, collapsed=False):
    qc = {} if close is None else {"species_close": close}
    return {"schema_version": schema, "id": gid, "qc": qc, "qc_flags": list(flags),
            "guess": {"query_hashes": 1000, "top": {"ani": top}, "hits": hits or [],
                      "species_complex": {"collapsed": collapsed},
                      "calls": {"species": {"taxon": taxon, "vote": vote}}}}


def close(other, gap):
    return {"other_species": other, "other_ani": None if gap is None else 1.0 - gap, "ani_gap": gap}


def test_sheet_takes_genomes_by_ncbi_or_curated_complex():
    meta = [{"id": "GCA_000000001.1_a", "species": "Rhizopus delemar"},
            {"id": "GCA_000000002.1_b", "species": "Fusarium graminearum"},        # FGSC: not asked for
            {"id": "GCA_000000003.2_c", "species": "Fusarium sp. X"},              # curated into FSSC
            {"id": "GCA_000000004.1_d", "species": "Fusarium solani"},             # no genome file
            {"id": "GCA_000000005.1_e", "species": "Aspergillus fumigatus"}]
    curated = {"GCA_000000003.2": "Fusarium falciforme", "GCA_000000001.1": "Rhizopus arrhizus"}
    rows, missing = sc.sheet_rows(meta, TABLE, curated, {"FSSC", "RAC"},
                                  lambda g: None if g.endswith("_d") else f"/g/{g}.fa.gz")
    assert [r["id"] for r in rows] == ["GCA_000000001.1_a", "GCA_000000003.2_c"] and missing == 1
    a, c = rows
    assert (a["ref"], a["path"], a["ncbi_code"], a["curated_species"]) == (
        "GCA_000000001.1_a", "/g/GCA_000000001.1_a.fa.gz", "RAC", "Rhizopus arrhizus")
    assert (c["ncbi_code"], c["curated_code"]) == ("", "FSSC")   # a provisional name is in no complex


def test_gap_and_outcome_per_genome():
    sheet = [{"id": "r1", "ncbi_species": "Rhizopus delemar", "ncbi_code": "RAC",
              "curated_species": "Rhizopus arrhizus", "curated_code": "RAC"},
             {"id": "s1", "ncbi_species": "Fusarium solani", "ncbi_code": "FSSC", "curated_species": "", "curated_code": ""},
             {"id": "o1", "ncbi_species": "Fusarium oxysporum", "ncbi_code": "FOSC", "curated_species": "", "curated_code": ""},
             {"id": "s2", "ncbi_species": "Fusarium solani", "ncbi_code": "FSSC", "curated_species": "", "curated_code": ""},
             {"id": "n1", "ncbi_species": "Fusarium solani", "ncbi_code": "FSSC", "curated_species": "", "curated_code": ""}]
    recs = {"r1": rec("r1", "Rhizopus delemar", "Rhizopus delemar", close("Rhizopus arrhizus", 0.004),
                      flags=["species_close_in_complex"]),
            "s1": rec("s1", "Fusarium solani", "Fusarium solani", close(None, None)),
            "o1": rec("o1", None, "Fusarium nirenbergiae", close("Fusarium oxysporum", 0.001), collapsed=True),
            "s2": rec("s2", "Fusarium graminearum", "Fusarium graminearum", close(None, None)),
            "n1": rec("n1", None, None)}                                           # no species vote: left out
    rows = {r["id"]: r for r in sc.per_genome(recs, sheet, TABLE)}
    assert set(rows) == {"r1", "s1", "o1", "s2"}
    r1 = rows["r1"]
    assert (r1["state"], r1["gap"], r1["ncbi_outcome"], r1["curated_outcome"], r1["flag"]) == (
        "called", 0.004, "right", "wrong, same complex", True)
    assert (rows["s1"]["gap"], rows["s1"]["ncbi_outcome"], rows["s1"]["curated_outcome"]) == (None, "right", "no label")
    assert (rows["o1"]["state"], rows["o1"]["ncbi_outcome"]) == ("collapsed", "wrong, same complex")
    assert rows["s2"]["ncbi_outcome"] == "wrong, other"
    md = sc.summarize(list(rows.values()), [0.0025, 0.005], "t")
    line = next(l for l in md.splitlines() if l.startswith("| RAC | curated | wrong, same complex |"))
    cells = [c.strip() for c in line.strip("|").split("|")]
    assert cells[3:] == ["1", "0", "0.0040", "0.0040", "0.0040", "0.0040", "0.0040", "0", "1"]
    line = next(l for l in md.splitlines() if l.startswith("| FSSC | ncbi | right |"))
    assert [c.strip() for c in line.strip("|").split("|")][3:5] == ["1", "1"]     # no other species within 0.1


def test_older_records_take_the_gap_from_the_listed_hits():
    hit = lambda sp, shared: {"lineage": ["", "", "", "", sp.split()[0], sp], "shared": shared}
    a9 = 0.9 ** (1 / 21)
    r = rec("x", "Fusarium solani", "Fusarium solani", schema=11,
            hits=[hit("Fusarium solani", 1000), hit("Fusarium sp. Z", 950), hit("Fusarium falciforme", 900)])
    gap, other, ani, src = sc.gap_of(r, "Fusarium solani", TABLE)
    assert (other, src) == ("Fusarium falciforme", "hits") and abs(gap - (1 - a9)) < 1e-9 and abs(ani - a9) < 1e-9
    # none of the listed hits is another species of the complex: a lower bound
    r = rec("x", "Fusarium solani", "Fusarium solani", schema=11,
            hits=[hit("Fusarium solani", 1000), hit("Fusarium solani", 900)])
    gap, other, _, src = sc.gap_of(r, "Fusarium solani", TABLE)
    assert src == "censored" and other == "" and abs(gap - (1 - a9)) < 1e-9
    # a schema 12 record without qc.species_close: the named species is in no complex
    assert sc.gap_of(rec("x", "A b", "A b"), "A b", TABLE) == (None, "", None, "qc")


def test_quantile_interpolates():
    assert sc.quantile([0.0, 1.0], 0.5) == 0.5 and sc.quantile([3.0], 0.95) == 3.0
