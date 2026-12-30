#!/usr/bin/env python3
"""Check reference genomes whose NCBI species and FusariumID marker label are in different complexes, by genome ANI.

The candidates were found with the marker labels, so they are checked here against something else: the whole-genome
ANI to the other labelled genomes (bench F1 all-pairs FracMinHash ANI). For each candidate:

  marker side  best ANI to a trusted genome of the marker label's complex (and that genome's label)
  NCBI side    best ANI to a trusted genome of the complex of the NCBI species
  nearest      the trusted genome nearest overall, and its complex

Verdict:
  confirmed     the nearest trusted genome is in the marker complex, at least MARGIN closer than the NCBI complex
  weak          nearest in the marker complex, but by less than MARGIN
  contradicted  the nearest trusted genome is in another complex than the marker label
  no evidence   no trusted genome of the marker complex in the ANI table

Reference genomes are those with a trusted label (sheet column label_ok = 1, one complex), leaving out every
candidate, so a candidate is never confirmed by another candidate.

usage: confirm_labels.py ANI.tsv SHEET.tsv TABLE.csv CANDIDATES.tsv [--margin 0.01] > confirm.tsv
  ANI.tsv         columns a, b, ani (bench F1 ani_s1000.tsv)
  SHEET.tsv       calib.py sheet: id, ncbi_species, fid_call, label_ok, label_complex
  TABLE.csv       PopSeq catalog/labels/species_complexes.csv
  CANDIDATES.tsv  column genome (ncbi_vs_fid_complex.tsv)
"""
from __future__ import annotations

import argparse
import csv
import sys

MARGIN = 0.01   # COMPLEX_MIN_MARGIN in crates/gmg-core/src/complexes.rs

FIELDS = ["genome", "ncbi_species", "ncbi_complex", "fid_call", "fid_complex", "marker_side_ani", "marker_side_genome",
          "marker_side_label", "ncbi_side_ani", "ncbi_side_genome", "nearest_complex", "nearest_label", "verdict",
          "proposed_curated_species"]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def confirm(ani_rows, sheet, table, candidates, margin=MARGIN):
    """Return one dict per candidate (FIELDS). `ani_rows` yields (a, b, ani)."""
    cand = set(candidates)
    complex_of = {r["species"]: r["complex_code"] for r in table}
    info = {r["id"]: r for r in sheet}
    trusted = {g: r["label_complex"] for g, r in info.items()
               if r.get("label_ok") == "1" and r.get("label_complex") and g not in cand}
    # best[(candidate, complex)] = (ani, genome)
    best: dict = {}
    for a, b, v in ani_rows:
        for q, ref in ((a, b), (b, a)):
            if q in cand and ref in trusted:
                k = (q, trusted[ref])
                if v > best.get(k, (-1.0, ""))[0]:
                    best[k] = (v, ref)
    out = []
    for g in candidates:
        r = info.get(g, {})
        ncbi = r.get("ncbi_species", "")
        ncbi_c = complex_of.get(ncbi, "")
        fid_c = r.get("label_complex", "")
        m = best.get((g, fid_c))
        n = best.get((g, ncbi_c)) if ncbi_c else None
        near = max(((v, ref, c) for (q, c), (v, ref) in best.items() if q == g), default=None)
        if m is None:
            verdict = "no evidence"
        elif near[2] != fid_c:
            verdict = "contradicted"
        elif n is None or m[0] - n[0] >= margin:
            verdict = "confirmed"
        else:
            verdict = "weak"
        calls = [s for s in r.get("fid_call", "").split(";") if s]
        out.append({
            "genome": g, "ncbi_species": ncbi, "ncbi_complex": ncbi_c,
            "fid_call": r.get("fid_call", ""), "fid_complex": fid_c,
            "marker_side_ani": f"{m[0]:.4f}" if m else "", "marker_side_genome": m[1] if m else "",
            "marker_side_label": info[m[1]]["fid_call"] if m else "",
            "ncbi_side_ani": f"{n[0]:.4f}" if n else "", "ncbi_side_genome": n[1] if n else "",
            "nearest_complex": near[2] if near else "", "nearest_label": info[near[1]]["fid_call"] if near else "",
            "verdict": verdict,
            # a species name only when the marker call is one species; a tie gives the complex's name in the note
            "proposed_curated_species": calls[0] if verdict == "confirmed" and len(calls) == 1 else "",
        })
    return out


def ani_reader(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = next(rd)
        ia, ib, iv = head.index("a"), head.index("b"), head.index("ani")
        for row in rd:
            yield row[ia], row[ib], float(row[iv])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ani")
    ap.add_argument("sheet")
    ap.add_argument("table")
    ap.add_argument("candidates")
    ap.add_argument("--margin", type=float, default=MARGIN)
    a = ap.parse_args(argv)
    with open(a.table, newline="") as fh:
        table = list(csv.DictReader(fh))
    cands = [r["genome"] for r in read_tsv(a.candidates)]
    rows = confirm(ani_reader(a.ani), read_tsv(a.sheet), table, cands, a.margin)
    w = csv.DictWriter(sys.stdout, FIELDS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
