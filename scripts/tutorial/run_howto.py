#!/usr/bin/env python3
"""Run the runnable tutorial (docs/tutorial.md) and check what it produced.

usage: run_howto.py [--doc docs/tutorial.md] [--workdir howto_work] [--bin-dir target/release] [--check-only]

1. Every fenced block whose info string is `sh run` is concatenated, in document order, into one bash script
   (`set -euo pipefail`, GMG_ROOT and PATH set) and run in --workdir. Each block is announced by a line
   `### [n] heading`. Output is streamed and kept in WORKDIR/howto.log.
2. checks() asserts the results against pinned values: the index checksum (data/golden/INDEX.txt), the six examples
   against data/golden/expected.tsv (the calls the golden panel pins for this index), the validate scores, the
   popsketch demo (exactly the planted samples excluded) and the S. cerevisiae cohort.

Exit 0 when every block and every check passes; 1 otherwise. Checks can be rerun alone with --check-only.
"""
import argparse, csv, hashlib, os, re, shlex, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GOLD = ROOT / "data" / "golden"
ANI_TOL = 0.0005
CALL_COLS = ["status", "best_rank", "call_phylum", "call_class", "call_order", "call_family", "call_genus", "call_species", "top_hit"]
DEMO_PLANTED = {"foreign", "half", "lowcov0", "lowcov1", "mixed"}
FENCE = re.compile(r"^```(.*)$")


def parse_blocks(text):
    """[(heading, info, code)] for every fenced block; heading is the nearest markdown heading above it."""
    out, heading, inblock, info, code = [], "", False, "", []
    for line in text.splitlines():
        m = FENCE.match(line)
        if m and not inblock:
            inblock, info, code = True, m.group(1).strip(), []
        elif m and inblock:
            out.append((heading, info, "\n".join(code)))
            inblock = False
        elif inblock:
            code.append(line)
        elif line.startswith("#"):
            heading = line.lstrip("#").strip()
    return out


def run_blocks(blocks, workdir, bin_dir):
    """Run the `sh run` blocks as one bash script in workdir. Returns (exit code, last block announced)."""
    lines = ["set -euo pipefail"]
    n = 0
    for heading, info, code in blocks:
        if info.split()[:2] != ["sh", "run"]:
            continue
        n += 1
        lines.append(f"printf '### [%d] %s\\n' {n} {shlex.quote(heading)}")
        lines.append(code)
    env = dict(os.environ, GMG_ROOT=str(ROOT), PATH=f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    workdir.mkdir(parents=True, exist_ok=True)
    last = ""
    with (workdir / "howto.log").open("w") as log:
        p = subprocess.Popen(["bash", "-c", "\n".join(lines) + "\n"], cwd=workdir, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in p.stdout:
            sys.stdout.write(line)
            log.write(line)
            if line.startswith("### ["):
                last = line.strip()
        rc = p.wait()
    return rc, last, n


def read_tsv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_flags(s):
    return ",".join(sorted(x for x in s.split(",") if x))


def compare_examples(got_rows, expected_rows):
    """got_rows, expected_rows: lists of dicts keyed by id-like columns. Returns a list of failure strings."""
    bad = []
    got = {r["query_id"]: r for r in got_rows}
    exp = {r["id"]: r for r in expected_rows}
    for i, e in exp.items():
        if i not in got:
            bad.append(f"{i}: missing from results.tsv")
            continue
        g = got[i]
        for c in CALL_COLS:
            if g[c] != e[c]:
                bad.append(f"{i} {c}: expected {e[c]!r}, got {g[c]!r}")
        if norm_flags(g["qc_flags"]) != norm_flags(e["qc_flags"]):
            bad.append(f"{i} qc_flags: expected {e['qc_flags']!r}, got {g['qc_flags']!r}")
        if (g["ani"] == "") != (e["ani"] == "") or (g["ani"] and abs(float(g["ani"]) - float(e["ani"])) > ANI_TOL):
            bad.append(f"{i} ani: expected {e['ani']}, got {g['ani']}")
    return bad


def check_index(work):
    idx = work / "bfd-reps-2026.10.5-s20000.gmgi"
    want = next(l.split()[1] for l in (GOLD / "INDEX.txt").read_text().splitlines() if l.startswith("sha256:"))
    if not idx.exists():
        return ["index file not found in the work folder (step 1)"]
    got = sha256(idx)
    return [] if got == want else [f"index sha256 {got} is not the pinned {want}"]


def check_examples(work):
    examples = [l.split("\t") for l in (ROOT / "examples" / "examples.tsv").read_text().splitlines()[1:]]
    accs = {row[1] for row in examples}
    expected = [r for r in read_tsv(GOLD / "expected.tsv") if r["id"] in accs]
    got_path = work / "scored" / "results.tsv"
    if not got_path.exists():
        return ["scored/results.tsv not written (step 2b)"]
    got = read_tsv(got_path)
    bad = compare_examples(got, expected)
    if {r["query_id"] for r in got} != accs:
        bad.append(f"results.tsv ids {sorted(r['query_id'] for r in got)} are not the six examples")
    return bad


def check_validate(work):
    md = work / "validation" / "validation.md"
    if not md.exists():
        return ["validation/validation.md not written (step 2d)"]
    text = md.read_text()
    bad = []
    if not re.search(r"^\| genus \| 5 \| 1\.000 \| 1\.000 .*\| 1\.000 \|$", text, re.M):
        bad.append("validate: genus row is not 5 inputs, precision 1.000, recall 1.000")
    if not re.search(r"^\| species \| 5 \| 0\.600 \| 1\.000 .*\| 0\.600 \|$", text, re.M):
        bad.append("validate: species row is not 5 inputs, called 0.600, precision 1.000, recall 0.600")
    return bad


def check_demo(work):
    qc = work / "demo_out" / "qc.tsv"
    if not qc.exists():
        return ["demo_out/qc.tsv not written (step 3a)"]
    rows = read_tsv(qc)
    excluded = {r["id"] for r in rows if r["status"] == "excluded"}
    bad = []
    if excluded != DEMO_PLANTED:
        bad.append(f"demo: excluded {sorted(excluded)}, expected exactly {sorted(DEMO_PLANTED)}")
    included = sum(1 for r in rows if r["status"] == "included")
    if included != 27:
        bad.append(f"demo: {included} samples in the analysis, expected 27")
    lc = work / "demo_out" / "label_check.tsv"
    if not lc.exists() or "g0s0" not in lc.read_text():
        bad.append("demo: label_check.tsv does not flag g0s0")
    return bad


def check_cohort(work):
    qc = work / "popsketch_cohort" / "qc.tsv"
    if not qc.exists():
        return ["popsketch_cohort/qc.tsv not written (step 3b)"]
    rows = {r["id"]: r for r in read_tsv(qc)}
    bad = []
    pombe = rows.get("GCA_056321735.1")
    if not pombe or pombe["status"] != "excluded" or "different_organism" not in pombe["flags"]:
        bad.append("cohort: S. pombe is not excluded with different_organism")
    for i in ("GCA_059919235.1", "GCF_000146045.2"):
        r = rows.get(i)
        if not r or r["status"] != "included" or r["flags"]:
            bad.append(f"cohort: {i} is not included and unflagged")
    for d in ("popsketch_cohort", "demo_out"):
        if not (work / d / "report.html").exists():
            bad.append(f"{d}/report.html not written")
    return bad


CHECKS = [("index", check_index), ("examples", check_examples), ("validate", check_validate),
          ("demo", check_demo), ("cohort", check_cohort)]


def run_checks(work):
    failures = 0
    for name, fn in CHECKS:
        bad = fn(work)
        print(f"{'PASS' if not bad else 'FAIL'} {name}")
        for b in bad:
            print(f"     {b}")
        failures += len(bad)
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--doc", default=str(ROOT / "docs" / "tutorial.md"))
    ap.add_argument("--workdir", default="howto_work")
    ap.add_argument("--bin-dir", default=str(ROOT / "target" / "release"))
    ap.add_argument("--check-only", action="store_true", help="skip the commands; only check the work folder")
    a = ap.parse_args()
    work = Path(a.workdir).resolve()
    if not a.check_only:
        if not (Path(a.bin_dir) / "gmg").exists():
            sys.exit(f"gmg not found in {a.bin_dir}: run `pixi run build` first")
        blocks = parse_blocks(Path(a.doc).read_text(encoding="utf-8"))
        rc, last, n = run_blocks(blocks, work, Path(a.bin_dir).resolve())
        if rc != 0:
            print(f"\nFAILED: {n} blocks; the command failed after '{last or 'the first block'}'. Log: {work / 'howto.log'}")
            sys.exit(1)
        print(f"\n{n} blocks ran.")
    failures = run_checks(work)
    if failures:
        print(f"\n{failures} check(s) failed.")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
