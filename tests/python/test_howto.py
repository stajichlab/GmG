"""scripts/tutorial/run_howto.py and docs/tutorial.md: the parser, the runnable blocks, and the comparison logic.

The full tutorial (downloads, six genomes, popsketch) is run by `python3 scripts/tutorial/run_howto.py` and by
.github/workflows/howto.yml; these tests are the fast part that runs with `pixi run pytest`.
"""
import importlib.util
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "tutorial.md"


def load():
    spec = importlib.util.spec_from_file_location("rh", ROOT / "scripts" / "tutorial" / "run_howto.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rh = load()


def test_parse_blocks_keeps_run_blocks_and_headings():
    text = "# Top\n\n## Step one\n\n```sh run\necho a\n```\n\n```sh\necho not run\n```\n\n## Step two\n\n```sh run\necho b\n```\n"
    blocks = rh.parse_blocks(text)
    assert [(h, i, c) for h, i, c in blocks] == [
        ("Step one", "sh run", "echo a"),
        ("Step one", "sh", "echo not run"),
        ("Step two", "sh run", "echo b"),
    ]


def test_run_blocks_are_numbered_and_valid_bash():
    blocks = rh.parse_blocks(DOC.read_text(encoding="utf-8"))
    runs = [c for _, i, c in blocks if i.split()[:2] == ["sh", "run"]]
    assert len(runs) == 7, "docs/tutorial.md has seven runnable blocks; update this count with the doc"
    script = "set -euo pipefail\n" + "\n".join(runs) + "\n"
    r = subprocess.run(["bash", "-n", "-c", script], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_doc_only_uses_subcommands_the_binaries_have():
    binaries = {"gmg": ROOT / "target" / "release" / "gmg", "popsketch": ROOT / "target" / "release" / "popsketch"}
    if not all(b.exists() for b in binaries.values()):
        pytest.skip("build first: pixi run build")
    blocks = rh.parse_blocks(DOC.read_text(encoding="utf-8"))
    used = set()
    for _, i, c in blocks:
        if i.split()[:2] == ["sh", "run"]:
            used.update(re.findall(r"(?:^|[;&|]\s*)(gmg|popsketch) ([a-z]+)\b", c, re.M))
    assert used, "no gmg or popsketch commands found in the runnable blocks"
    for prog, sub in sorted(used):
        out = subprocess.run([str(binaries[prog]), "--help"], capture_output=True, text=True).stdout
        assert re.search(rf"^\s+{sub}\b", out, re.M), f"{prog} has no subcommand {sub!r} (used in docs/tutorial.md)"


def row(id_, **kw):
    base = {"query_id": id_, "id": id_, "status": "ok", "best_rank": "genus", "call_phylum": "Ascomycota",
            "call_class": "", "call_order": "", "call_family": "", "call_genus": "Saccharomyces", "call_species": "",
            "top_hit": "GCF_1", "qc_flags": "", "ani": "0.9954"}
    base.update(kw)
    return base


def test_compare_examples_accepts_matching_rows_and_reports_each_difference():
    expected = [row("A")]
    assert rh.compare_examples([row("A")], expected) == []
    # flags are compared as sets; ANI within tolerance is accepted
    assert rh.compare_examples([row("A", qc_flags="b,a", ani="0.99545")], [row("A", qc_flags="a,b")]) == []
    bad = rh.compare_examples([row("A", call_genus="Candida", ani="0.97")], expected)
    assert any("call_genus" in b for b in bad)
    assert any("ani" in b for b in bad)
    assert rh.compare_examples([], expected) == ["A: missing from results.tsv"]


def test_norm_flags_ignores_order_and_empties():
    assert rh.norm_flags("short_genome,,fragmented") == rh.norm_flags("fragmented,short_genome")
    assert rh.norm_flags("") == ""
