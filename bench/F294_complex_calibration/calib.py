#!/usr/bin/env python3
"""F294: calibrate the species-complex call (floor, margin) and the complex mixture check (#294).

Labels: FusariumID marker calls of bench F1 (genome_results/labels.tsv), trusted only when the call is within marker
distance 0.01 over at least 4 loci (the quality filter of #294: four FOSC genomes with failed calls, distance
0.04-0.14 on 2-4 loci, looked like FFSC or FSAMSC). A genome's label complex is the PopSeq complex of its called
species; a tie across complexes has no label complex.

Subcommands:
  sheet  LABELS PATHS TABLE OUT.tsv        sample sheet (id, path, ref) of every labelled genome + label columns
  mixes  SHEET OUTDIR [--seed 1]           in-silico mixtures: FASTA files in OUTDIR, OUTDIR/sheet.tsv, OUTDIR/exclude.txt
  score  RESULTS.jsonl SHEET [--mixes MIXSHEET]   numbers for reports/validation/complex_mixture.md (stdout, Markdown)

Mixtures: the base genome's contigs plus pieces (100 kb) of a contaminant genome of another complex, added in random
order until the contaminant is the stated share of the mixed assembly's bases. Each base is hidden from its own query
(sheet column ref, `gmg run --exclude-level self`); the contaminant genomes are hidden from every query
(exclude.txt, `--exclude-ids`), so the second complex is detected from other genomes of it.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import random
import sys
from pathlib import Path

MAX_DIST, MIN_LOCI = 0.01, 4
PIECE = 100_000
FRACTIONS = (0.02, 0.05, 0.10, 0.20)
# base complex -> contaminant complexes; FNSC is the nearest complex to FOSC (genome ANI up to 0.957)
DESIGN = {"FOSC": ("FSSC", "FFSC", "FNSC"), "FSSC": ("FOSC",), "FGSC": ("FOSC", "FSAMSC")}
N_BASES = {"FOSC": 8, "FSSC": 4, "FGSC": 4}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_table(path):
    with open(path, newline="") as fh:
        return {r["species"]: r for r in csv.DictReader(fh)}


def label_complex(call: str, table: dict) -> str:
    codes = {table[s]["complex_code"] if s in table else "" for s in call.split(";") if s}
    return codes.pop() if len(codes) == 1 else ""


def cmd_sheet(a):
    table = load_table(a.table)
    paths = {Path(p.strip()).name.split(".fa")[0]: p.strip() for p in open(a.paths) if p.strip()}
    out = []
    for r in read_tsv(a.labels):
        g = r["genome"]
        if g not in paths:
            continue
        ok = r["fid_call"] != "" and float(r["fid_dist"] or 9) <= MAX_DIST and int(r["n_loci_hit"] or 0) >= MIN_LOCI
        out.append({"id": g, "path": paths[g], "ref": g, "ncbi_species": r["ncbi_species"], "fid_call": r["fid_call"],
                    "label_ok": int(ok), "label_complex": label_complex(r["fid_call"], table) if ok else ""})
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    c = collections.Counter(r["label_complex"] for r in out if r["label_ok"] == 1)
    print(f"{len(out)} genomes, {sum(r['label_ok'] for r in out)} with a trusted label; by complex {dict(c.most_common(8))}",
          file=sys.stderr)


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def cmd_mixes(a):
    rng = random.Random(a.seed)
    rows = [r for r in read_tsv(a.sheet) if r["label_ok"] == "1" and r["label_complex"]]
    by = collections.defaultdict(list)
    for r in rows:
        by[r["label_complex"]].append(r)
    # one genome per FusariumID species where possible, so the bases are not near-clones
    def pick(code, n):
        seen, out = set(), []
        for r in rng.sample(by[code], len(by[code])):
            if r["fid_call"] not in seen:
                seen.add(r["fid_call"])
                out.append(r)
            if len(out) == n:
                break
        return out
    # sorted: a set's order changes between Python processes, which changed the draws for the same seed
    contaminants = {c: pick(c, 1)[0] for c in sorted({x for v in DESIGN.values() for x in v})}
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sheet = []
    for base_code, conts in DESIGN.items():
        for base in pick(base_code, N_BASES[base_code]):
            bseqs = list(read_fasta(base["path"]))
            blen = sum(len(s) for _, s in bseqs)
            for cc in conts:
                cont = contaminants[cc]
                pieces = [(f"{n}_{i}", s[i:i + PIECE]) for n, s in read_fasta(cont["path"]) for i in range(0, len(s), PIECE)]
                rng.shuffle(pieces)
                for f in FRACTIONS:
                    added, take = 0, []
                    for n, s in pieces:
                        if added / (blen + added) >= f:
                            break
                        take.append((n, s))
                        added += len(s)
                    mid = f"mix_{base['id']}__{cc}_{int(f * 100):02d}"
                    with open(outdir / f"{mid}.fa", "w") as fh:
                        for n, s in bseqs:
                            fh.write(f">base_{n}\n{s}\n")
                        for n, s in take:
                            fh.write(f">cont_{n}\n{s}\n")
                    sheet.append({"id": mid, "path": f"{mid}.fa", "ref": base["id"], "base_complex": base_code,
                                  "cont_complex": cc, "cont_genome": cont["id"], "fraction": f,
                                  "actual_fraction": round(added / (blen + added), 4)})
    with open(outdir / "sheet.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(sheet[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sheet)
    (outdir / "exclude.txt").write_text("".join(f"{c['id']}\n" for c in contaminants.values()))
    print(f"{len(sheet)} mixtures in {outdir}", file=sys.stderr)


# the rule of crates/gmg-core/src/classify.rs (COMPLEX_MIXTURE_MIN_*), recomputed from qc.complex_mixture so that a run
# made before a change of the rule can be scored with the current one
RULE = {"fraction": 0.01, "hashes": 20, "concentration": 0.5, "fraction_of_rest": 0.5}


def flagged(rec) -> bool:
    s = ((rec.get("qc") or {}).get("complex_mixture") or {}).get("second")
    return bool(s) and (s["explained_fraction"] >= RULE["fraction"] and s["hashes"] >= RULE["hashes"]
                        and s["concentration"] >= RULE["concentration"]
                        and s["fraction_of_rest"] >= RULE["fraction_of_rest"])


def records(path):
    with open(path) as fh:
        return {r["id"]: r for r in map(json.loads, fh)}


def cx(rec):
    g = rec.get("guess") or {}
    return g.get("species_complex") or {}


def cmd_score(a):
    recs = records(a.results)
    sheet = {r["id"]: r for r in read_tsv(a.sheet)}
    print(f"## {a.results}\n")
    # complex calls against trusted labels
    rows = collections.defaultdict(collections.Counter)
    for gid, s in sheet.items():
        r = recs.get(gid)
        if r is None or s["label_ok"] != "1":
            continue
        lab = s["label_complex"] or "(none)"
        c = cx(r)
        if not c:
            out = "no complex"
        elif not c.get("resolved"):
            out = "unresolved"
        elif c["code"] == s["label_complex"]:
            out = "right"
        else:
            out = f"wrong ({c['code']})"
        rows[lab][out] += 1
        if flagged(r):
            rows[lab]["mixture flagged"] += 1
    keys = ["right", "unresolved", "no complex", "mixture flagged"]
    wrong = sorted({k for v in rows.values() for k in v if k.startswith("wrong")})
    print("| label complex | genomes | " + " | ".join(keys + wrong) + " |")
    print("|---|---|" + "---|" * (len(keys) + len(wrong)))
    for lab in sorted(rows, key=lambda k: -sum(rows[k][x] for x in ["right", "unresolved", "no complex"] + wrong)):
        v = rows[lab]
        n = sum(v[x] for x in ["right", "unresolved", "no complex"] + wrong)
        print(f"| {lab} | {n} | " + " | ".join(str(v[k]) for k in keys + wrong) + " |")
    print(f"\nFlag rule: {RULE}. Clean genomes flagged:")
    for gid in sorted(g for g in sheet if g in recs and sheet[g]["label_ok"] == "1" and flagged(recs[g])):
        s = recs[gid]["qc"]["complex_mixture"]["second"]
        print(f"- {gid} (label {sheet[gid]['label_complex']}, NCBI {sheet[gid]['ncbi_species']}): {s['code']} "
              f"({s['species']}) {s['explained_fraction']:.4f} of all hashes, {s['fraction_of_rest']:.2f} of the rest, "
              f"concentration {s['concentration']:.2f}")
    if not a.mixes:
        return
    mix = read_tsv(a.mixes)
    det = collections.defaultdict(lambda: [0, 0, 0])  # flagged, complex kept, n
    for s in mix:
        r = recs.get(s["id"])
        if r is None:
            continue
        k = (s["base_complex"], s["cont_complex"], s["fraction"])
        det[k][2] += 1
        det[k][0] += flagged(r)
        c = cx(r)
        det[k][1] += bool(c and c.get("resolved") and c["code"] == s["base_complex"])
    print("\n| base | contaminant | share of bases | flagged | base complex still called | mixtures |\n|---|---|---|---|---|---|")
    for k in sorted(det):
        f, kept, n = det[k]
        print(f"| {k[0]} | {k[1]} | {float(k[2]):.2f} | {f}/{n} | {kept}/{n} | {n} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("sheet")
    p.add_argument("labels"); p.add_argument("paths"); p.add_argument("table"); p.add_argument("out")
    p = sub.add_parser("mixes")
    p.add_argument("sheet"); p.add_argument("outdir"); p.add_argument("--seed", type=int, default=1)
    p = sub.add_parser("score")
    p.add_argument("results"); p.add_argument("sheet"); p.add_argument("--mixes")
    a = ap.parse_args()
    {"sheet": cmd_sheet, "mixes": cmd_mixes, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    main()
