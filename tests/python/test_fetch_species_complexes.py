"""scripts/fetch_species_complexes.sh: downloads PopSeq's catalog/labels/species_complexes.csv. No network: the base URL
points at a local folder laid out like raw.githubusercontent.com (file://)."""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "fetch_species_complexes.sh"
# the system shell: macOS /bin/bash is 3.2, which the script must also run under
SHELL = "/bin/bash" if Path("/bin/bash").exists() else "bash"

TABLE = (
    "species,complex,complex_code,parent_code,collapse,name_source,source_id\n"
    "Fusarium oxysporum,Fusarium oxysporum species complex (FOSC),FOSC,,1,fusariumid,fusariumid_2026-06-23\n"
    "Fusarium graminearum,Fusarium graminearum species complex (FGSC),FGSC,FSAMSC,0,published_list,aoki_2012_fgsc\n"
)


def _repo(tmp_path, ref, text):
    d = tmp_path / "raw" / ref / "catalog" / "labels"
    d.mkdir(parents=True)
    (d / "species_complexes.csv").write_text(text)
    return {"GMG_POPSEQ_RAW": f"file://{tmp_path / 'raw'}", "PATH": "/usr/bin:/bin:/usr/sbin:/sbin"}


def _run(env, *args):
    return subprocess.run([SHELL, str(SCRIPT), *map(str, args)], capture_output=True, text=True, env=env)


def test_downloads_the_table_from_main_or_a_ref(tmp_path):
    env = _repo(tmp_path, "main", TABLE)
    out = tmp_path / "c.csv"
    r = _run(env, out)
    assert r.returncode == 0, r.stderr
    assert out.read_text() == TABLE
    assert "wrote 2 species" in r.stderr and "PopSeq main" in r.stderr and "sha256 " in r.stderr
    (tmp_path / "raw" / "abc123" / "catalog" / "labels").mkdir(parents=True)
    (tmp_path / "raw" / "abc123" / "catalog" / "labels" / "species_complexes.csv").write_text(TABLE)
    r = _run(env, out, "--ref", "abc123")
    assert r.returncode == 0 and "PopSeq abc123" in r.stderr


def test_wrong_file_or_missing_ref_is_an_error_and_writes_nothing(tmp_path):
    env = _repo(tmp_path, "main", "<html>not found</html>\n")
    out = tmp_path / "c.csv"
    r = _run(env, out)
    assert r.returncode == 1 and "unexpected header" in r.stderr
    assert not out.exists()
    r = _run(env, out, "--ref", "nope")
    assert r.returncode == 1 and "could not download" in r.stderr
    assert not out.exists()
    assert _run(env).returncode == 2


def test_header_only_table_is_an_error(tmp_path):
    env = _repo(tmp_path, "main", TABLE.splitlines()[0] + "\n")
    r = _run(env, tmp_path / "c.csv")
    assert r.returncode == 1 and "no rows" in r.stderr
