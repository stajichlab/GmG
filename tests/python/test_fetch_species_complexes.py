"""scripts/fetch_species_complexes.sh on a tiny FusariumID-format zip: the table it writes is what `gmg --species-complexes` reads."""
import subprocess
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "fetch_species_complexes.sh"
# the system shell: macOS /bin/bash is 3.2, which the script must also run under (see the script's comment on arrays)
SHELL = "/bin/bash" if Path("/bin/bash").exists() else "bash"

FASTA = (
    ">1|CBS 100001|MN000001|Fusarium oxysporum, <em>F. oxysporum</em> species complex (FOSC), soil|tef1 (n1)\n"
    "ACGTACGTAC\n"
    ">2|CBS 100002|MN000002|Fusarium graminearum, <em>F. graminearum</em> species complex (FGSC), maize|tef1 (n1)\n"
    "ACGTTTGTAC\n"
    ">3|CBS 100003|MN000003|Fusarium nirenbergiae, <em>F. oxysporum</em> species complex (FOSC), water|tef1 (n1)\n"
    "ACGTACGTAA\n"
)


def _rows(path):
    return [line.split("\t") for line in path.read_text().splitlines() if line and not line.startswith(("#", "species\t"))]


def test_zip_to_table_collapses_fosc_only(tmp_path):
    z = tmp_path / "sequencesindatabase01012026.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("fusarioidID01012026.fas", FASTA)
    out = tmp_path / "complexes.tsv"
    r = subprocess.run([SHELL, str(SCRIPT), str(z), str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = {sp: (cx, col) for sp, cx, col in _rows(out)}
    assert rows["Fusarium oxysporum"] == ("Fusarium oxysporum species complex (FOSC)", "1")
    assert rows["Fusarium nirenbergiae"] == ("Fusarium oxysporum species complex (FOSC)", "1")
    assert rows["Fusarium graminearum"][1] == "0"
    # the temporary folder is removed
    assert not any(p.name.startswith("gmg_fid.") for p in Path(tmp_path).glob("gmg_fid.*"))


def test_a_failed_run_is_an_error_not_an_empty_table(tmp_path):
    fas = tmp_path / "bad.fas"
    fas.write_text(">only_a_header\n")  # not a FusariumID header: the parser stops
    out = tmp_path / "c.tsv"
    r = subprocess.run([SHELL, str(SCRIPT), str(fas), str(out)], capture_output=True, text=True)
    assert r.returncode != 0 and "unexpected header" in r.stderr
    assert not out.exists()


def test_plain_fasta_is_accepted_and_missing_input_fails(tmp_path):
    fas = tmp_path / "fid.fas"
    fas.write_text(FASTA)
    out = tmp_path / "c.tsv"
    assert subprocess.run([SHELL, str(SCRIPT), str(fas), str(out)], capture_output=True).returncode == 0
    assert len(_rows(out)) == 3
    r = subprocess.run([SHELL, str(SCRIPT), str(tmp_path / "nope.zip"), str(out)], capture_output=True, text=True)
    assert r.returncode == 1 and "no such file" in r.stderr
