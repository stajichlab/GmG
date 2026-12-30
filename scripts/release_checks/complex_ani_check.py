#!/usr/bin/env python3
"""Check the species-complex floor against genome ANI (issue #294).

For every collapsing complex (PopSeq table column `collapse` = 1, today FOSC) the floor `COMPLEX_MIN_ANI`
(crates/gmg-core/src/complexes.rs) must sit above the highest genome ANI between a genome of the complex and a genome
of any other complex, and at or below the weakest link that joins the complex's species (single linkage over
species; species ANI = the highest genome pair). Other complexes are reported, not checked: gmg only annotates them.

Labels: FusariumID marker calls (bench F1 `genome_results/labels.tsv`), trusted only within marker distance 0.01 over
at least 4 loci; a tie keeps every name and must stay in one complex. Without that filter four FOSC genomes with failed
marker calls look like FFSC or FSAMSC genomes at ANI 0.997 (#294).

With `--index-meta`, also lists the species of the reference index in the genera of the table that the table does
not name (a name gmg can call but cannot place in a complex).

usage: complex_ani_check.py ANI.tsv LABELS.tsv TABLE.csv [--floor 0.97] [--index-meta meta.tsv] > report.md
  ANI.tsv     all-pairs genome ANI with columns a, b, ani (bench F1 ani_s1000.tsv)
  LABELS.tsv  columns genome, fid_call, fid_dist, n_loci_hit
  TABLE.csv   PopSeq catalog/labels/species_complexes.csv
Exit status 1 when a check fails.
"""
from __future__ import annotations

import argparse
import collections
import csv
import re
import sys
from pathlib import Path

MAX_DIST, MIN_LOCI = 0.01, 4
# provisional names, which gmg does not call as species (crates/gmg-core/src/index.rs is_placeholder_species)
PLACEHOLDER = {"sp.", "cf.", "aff.", "nr.", "spp."}
RS = Path(__file__).resolve().parents[2] / "crates" / "gmg-core" / "src" / "complexes.rs"


def floor_from_source() -> float:
    m = re.search(r"pub const COMPLEX_MIN_ANI: f64 = ([0-9.]+);", RS.read_text())
    return float(m.group(1))


def load_labels(path, table):
    """genome -> (complex code, [species]) for trusted labels in one complex."""
    out, skipped = {}, collections.Counter()
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sps = [s for s in r["fid_call"].split(";") if s]
            if not sps:
                skipped["no call"] += 1
                continue
            if float(r["fid_dist"] or 9) > MAX_DIST or int(r["n_loci_hit"] or 0) < MIN_LOCI:
                skipped["failed quality filter"] += 1
                continue
            codes = {table[s]["complex_code"] if s in table else None for s in sps}
            if None in codes:
                skipped["species not in the table"] += 1
                continue
            if len(codes) > 1:
                skipped["tie across complexes"] += 1
                continue
            out[r["genome"]] = (codes.pop(), sps)
    return out, skipped


def bottleneck(species, edges):
    """Single linkage: the weakest edge that joins all `species` (None if they never join), and the components."""
    parent = {s: s for s in species}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    comps, last = len(species), None
    for v, a, b in sorted(edges, reverse=True):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            comps -= 1
            last = (v, a, b)
            if comps == 1:
                break
    return (last if comps == 1 else None), comps


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ani")
    ap.add_argument("labels")
    ap.add_argument("table")
    ap.add_argument("--floor", type=float, default=None, help="default: COMPLEX_MIN_ANI in complexes.rs")
    ap.add_argument("--index-meta", help="index metadata TSV (columns genus, species) for the coverage list")
    a = ap.parse_args(argv)
    floor = a.floor if a.floor is not None else floor_from_source()
    with open(a.table, newline="") as fh:
        table = {r["species"]: r for r in csv.DictReader(fh)}
    collapse = {r["complex_code"] for r in table.values() if r["collapse"] == "1"}
    labels, skipped = load_labels(a.labels, table)

    sp_best = {}                                   # (species a, species b) -> highest genome ANI
    cross = collections.defaultdict(lambda: (0.0, "", ""))   # (complex, other complex) -> (max, genome, genome)
    with open(a.ani, newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        head = next(r)
        ia, ib, iv = head.index("a"), head.index("b"), head.index("ani")
        for row in r:
            la, lb = labels.get(row[ia]), labels.get(row[ib])
            if not la or not lb:
                continue
            v = float(row[iv])
            if la[0] != lb[0]:
                for x, y, gx, gy in ((la[0], lb[0], row[ia], row[ib]), (lb[0], la[0], row[ib], row[ia])):
                    if v > cross[(x, y)][0]:
                        cross[(x, y)] = (v, gx, gy)
                continue
            for sa in la[1]:
                for sb in lb[1]:
                    if sa != sb:
                        k = (min(sa, sb), max(sa, sb))
                        sp_best[k] = max(sp_best.get(k, 0.0), v)

    n_by = collections.Counter(c for c, _ in labels.values())
    print(f"# Species-complex floor check (floor {floor})\n")
    print(f"Trusted labels: {len(labels)} genomes; left out: {dict(skipped)}.\n")
    print("| complex | genomes | species | weakest link (species ANI) | nearest other complex (genome ANI) | check |")
    print("|---|---|---|---|---|---|")
    failed = False
    for code in sorted(n_by, key=lambda c: -n_by[c]):
        species = sorted({s for c, ss in labels.values() if c == code for s in ss})
        edges = [(v, x, y) for (x, y), v in sp_best.items() if x in species and y in species]
        link, comps = bottleneck(species, edges)
        near = max(((v, o, gx, gy) for (c, o), (v, gx, gy) in cross.items() if c == code), default=None)
        link_txt = f"{link[0]:.4f} ({link[1]} - {link[2]})" if link else f"not joined ({comps} groups)"
        near_txt = f"{near[0]:.4f} ({near[1]}: {near[2]} - {near[3]})" if near else "none"
        if code in collapse:
            ok = (near is None or near[0] < floor) and (link is not None and link[0] >= floor)
            failed |= not ok
            check = "PASS" if ok else "FAIL"
        else:
            check = "annotation only"
        print(f"| {code} | {n_by[code]} | {len(species)} | {link_txt} | {near_txt} | {check} |")
    if a.index_meta:
        genera = {s.split()[0] for s in table}
        with open(a.index_meta, newline="") as fh:
            names = collections.Counter(r["species"] for r in csv.DictReader(fh, delimiter="\t")
                                        if r.get("genus") in genera and r.get("species"))
        missing = sorted((n, s) for s, n in names.items()
                         if s not in table and not PLACEHOLDER & set(s.split()[1:2]))
        print(f"\nReference species in the table's genera that the table does not name: {len(missing)} "
              f"({sum(n for n, _ in missing)} genomes)\n")
        for n, s in sorted(missing, reverse=True):
            print(f"- {s} ({n})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
