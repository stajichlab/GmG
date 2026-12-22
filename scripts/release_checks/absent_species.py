#!/usr/bin/env python3
"""Absent-species test for the reads species cutoff (issue #226).

A read set from a species that is NOT in the reference must not be given a species call. The test takes pairs of
closely related species (different phyla), hides every genome of the query's species from the reference
(`gmg run --exclude-level species`), classifies simulated reads of that species, and counts the species calls.
Any species call is wrong here. The same pairs also run a control: reads of the closest relative, with only the
read's own genome hidden (`--exclude-level self`), so the relative is still in the reference; its species calls
measure how often a present species is named.

Subcommands
  pick   choose one close cross-species pair per phylum from skani pair tables (ANI in a window)
  sheet  write the sample sheet for the simulated reads (id, path, expected, ref) and print the per-set plan
  score  tabulate false species calls and control sensitivity for each `gmg run` output directory
  thresholds  write a threshold file: the shipped `known` set with the species ANI cutoff (min_ani[5]) changed

usage:
  absent_species.py pick  --meta META.tsv --pairs 'skani/*.tsv' [--lo 98.0 --hi 99.7 --target 99.0] -o pairs.tsv
  absent_species.py sheet --pairs pairs.tsv --genomes DIR --reads DIR -o sheet.tsv [--coverages 5 20]
  absent_species.py score --run LABEL=DIR[,DIR2] [--run ...] --sheet sheet.tsv -o table.md
"""
import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

# Species labels that are not a single named species: hybrids, uncultured taxa, and placeholder names.
BAD_LABEL_MARKS = (" x ", "uncultured", "environmental", "metagenome")

# Cutoffs compared in the test (the species ANI cutoff of the shipped `known` set is 0.9938).
CUTOFFS = (0.9938, 0.99, 0.985, 0.98)

PAIR_FIELDS = ["phylum", "ani", "absent_species", "relative_species", "absent_genome", "relative_genome",
               "n_genomes_absent", "n_genomes_relative"]


def clean_label(label):
    """True for a species label that names one species (not a hybrid, uncultured or metagenome entry)."""
    low = (label or "").lower()
    if not label or any(m in low for m in BAD_LABEL_MARKS) or low.endswith(" sp.") or " sp. " in low:
        return False
    return True


def read_meta(path):
    with open(path) as f:
        return {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}


def read_pairs(globs):
    """Genome pairs with ANI in percent, from skani pair tables (the `Ref_file`/`Query_file` columns, one row per pair)."""
    out = {}
    for pattern in globs:
        for fn in sorted(glob.glob(pattern)):
            with open(fn) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    a = os.path.basename(r["Ref_file"]).replace(".fa.gz", "").replace(".fna.gz", "")
                    b = os.path.basename(r["Query_file"]).replace(".fa.gz", "").replace(".fna.gz", "")
                    if a == b:
                        continue
                    out[tuple(sorted((a, b)))] = float(r["ANI"])
    return out


def pick(meta, pairs, lo, hi, target):
    """One pair per phylum: the cross-species pair with ANI in [lo, hi] closest to `target`. The absent species is the one
    with fewer genomes in the reference, so the relative keeps genomes for the control."""
    n_genomes = defaultdict(int)
    for r in meta.values():
        n_genomes[r["species"]] += 1
    best = {}
    for (a, b), ani in pairs.items():
        if not (lo <= ani <= hi):
            continue
        ma, mb = meta.get(a), meta.get(b)
        if ma is None or mb is None:
            continue
        sa, sb = ma["species"], mb["species"]
        if sa == sb or not clean_label(sa) or not clean_label(sb):
            continue
        phylum = ma["phylum"]
        if not phylum or phylum != mb["phylum"]:
            continue
        if n_genomes[sa] > n_genomes[sb]:
            a, b, ma, mb, sa, sb = b, a, mb, ma, sb, sa
        score = abs(ani - target)
        if phylum not in best or score < best[phylum][0]:
            best[phylum] = (score, {
                "phylum": phylum, "ani": f"{ani:.2f}", "absent_species": sa, "relative_species": sb,
                "absent_genome": a, "relative_genome": b,
                "n_genomes_absent": n_genomes[sa], "n_genomes_relative": n_genomes[sb],
            })
    return [best[p][1] for p in sorted(best)]


def write_tsv(path, fields, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def sheet_rows(pairs, genomes_dir, reads_dir, coverages):
    """Sample-sheet rows. Per pair: `abs` = reads of the absent species (ref = its genome, species-level hiding);
    `ctl` = reads of the relative (ref = its genome, self-level hiding, so its other genomes stay in the reference).
    The control needs the relative to have at least two genomes; otherwise it is skipped."""
    rows = []
    for p in pairs:
        roles = [("abs", p["absent_species"], p["absent_genome"], "species")]
        if int(p["n_genomes_relative"]) >= 2:
            roles.append(("ctl", p["relative_species"], p["relative_genome"], "self"))
        for role, species, genome, level in roles:
            for cov in coverages:
                sid = f"{role}_{p['phylum']}_{genome}_{cov}x".replace(" ", "_")
                rows.append({
                    "id": sid,
                    "path": os.path.join(reads_dir, sid + ".fastq.gz"),
                    "expected": species,
                    "ref": genome,
                    "level": level,
                    "role": role,
                    "phylum": p["phylum"],
                    "source_genome": os.path.join(genomes_dir, genome + ".fa.gz"),
                    "coverage": cov,
                    "relative_species": p["relative_species"],
                })
    return rows


def read_results(run_dirs):
    """Rows of the results.tsv files of one or more `gmg run` output directories (the absent and control runs differ in
    their exclusion level, so they are run apart and scored together)."""
    rows = []
    for run_dir in run_dirs:
        with open(os.path.join(run_dir, "results.tsv")) as f:
            rows.extend(csv.DictReader(f, delimiter="\t"))
    return rows


def species_call(row):
    return (row.get("call_species") or "").strip()


def score(runs, sheet):
    """Markdown table per run (cutoff): absent sets with any species call (false), named as the relative species, with a
    genus call, and the control sensitivity (relative sets named as their own species). `sheet` maps each set id to its
    role, expected species and relative species (the rows `sheet` writes)."""
    by_id = {r["id"]: r for r in sheet}
    lines = ["| run | absent sets | false species call | ...named as the relative | genus call | control sets | control named as its species |",
             "|---|---|---|---|---|---|---|"]
    detail = ["", "| run | set | expected | species call | genus call | withheld |", "|---|---|---|---|---|---|"]
    for label, run_dir in runs:
        rows = read_results(run_dir.split(","))
        n_abs = n_false = n_rel = n_gen = n_ctl = n_ctl_ok = 0
        seen = set()
        for r in rows:
            sid = r.get("query_id", "")
            meta = by_id.get(sid)
            if meta is None:
                continue
            seen.add(sid)
            call = species_call(r)
            genus = (r.get("call_genus") or "").strip()
            withheld = (r.get("withheld_species") or r.get("withheld") or "").strip()
            detail.append(f"| {label} | {sid} | {meta['expected']} | {call or '-'} | {genus or '-'} | {withheld or '-'} |")
            if meta["role"] == "abs":
                n_abs += 1
                n_false += bool(call)
                n_rel += bool(call) and call == meta["relative_species"]
                n_gen += bool(genus)
            elif meta["role"] == "ctl":
                n_ctl += 1
                n_ctl_ok += call == meta["expected"]
        missing = len(by_id) - len(seen)
        if missing:
            print(f"{label}: {missing} sheet sets have no row in {run_dir}", file=sys.stderr)
        lines.append(
            f"| {label} | {n_abs} | {n_false} ({100 * n_false / max(n_abs, 1):.1f}%) | {n_rel} | {n_gen} | "
            f"{n_ctl} | {n_ctl_ok} ({100 * n_ctl_ok / max(n_ctl, 1):.1f}%) |")
    return "\n".join(lines + detail) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pick")
    p.add_argument("--meta", required=True)
    p.add_argument("--pairs", action="append", required=True, help="glob of skani pair tables (repeatable)")
    p.add_argument("--lo", type=float, default=98.0)
    p.add_argument("--hi", type=float, default=99.7)
    p.add_argument("--target", type=float, default=99.0)
    p.add_argument("-o", "--out", required=True)
    s = sub.add_parser("sheet")
    s.add_argument("--pairs", required=True)
    s.add_argument("--genomes", required=True)
    s.add_argument("--reads", required=True)
    s.add_argument("--coverages", nargs="+", type=float, default=[5.0, 20.0])
    s.add_argument("-o", "--out", required=True)
    c = sub.add_parser("score")
    c.add_argument("--run", action="append", required=True, help="LABEL=RUN_DIR (repeatable)")
    c.add_argument("--sheet", required=True, help="the sheet written by `sheet`")
    c.add_argument("-o", "--out", required=True)
    t = sub.add_parser("thresholds")
    t.add_argument("--base", required=True, help="the shipped known threshold file")
    t.add_argument("--cutoff", required=True, type=float, help="the species ANI cutoff")
    t.add_argument("-o", "--out", required=True)
    a = ap.parse_args(argv)

    if a.cmd == "pick":
        meta = read_meta(a.meta)
        pairs = read_pairs(a.pairs)
        rows = pick(meta, pairs, a.lo, a.hi, a.target)
        write_tsv(a.out, PAIR_FIELDS, rows)
        for r in rows:
            print(f"{r['phylum']}\t{r['ani']}\t{r['absent_species']}\t{r['relative_species']}", file=sys.stderr)
        if len(rows) < 5:
            print(f"only {len(rows)} phyla have a pair in [{a.lo}, {a.hi}]", file=sys.stderr)
    elif a.cmd == "sheet":
        with open(a.pairs) as f:
            pairs = list(csv.DictReader(f, delimiter="\t"))
        rows = sheet_rows(pairs, a.genomes, a.reads, a.coverages)
        fields = ["id", "path", "expected", "ref", "level", "role", "phylum", "source_genome", "coverage", "relative_species"]
        write_tsv(a.out, fields, rows)
        print(f"{len(rows)} read sets", file=sys.stderr)
    elif a.cmd == "thresholds":
        import json
        with open(a.base) as f:
            th = json.load(f)
        th["min_ani"][5] = a.cutoff
        th["_note"] = f"Absent-species test (#226): the shipped known set with the species ANI cutoff set to {a.cutoff}."
        with open(a.out, "w") as f:
            json.dump(th, f, indent=1)
            f.write("\n")
    elif a.cmd == "score":
        with open(a.sheet) as f:
            sheet = list(csv.DictReader(f, delimiter="\t"))
        runs = [tuple(x.split("=", 1)) for x in a.run]
        with open(a.out, "w") as f:
            f.write(score(runs, sheet))
    return 0


if __name__ == "__main__":
    sys.exit(main())
