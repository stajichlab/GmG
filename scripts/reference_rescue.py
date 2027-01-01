#!/usr/bin/env python3
"""Rescue check for the reference gate (#303, owner decision 2027-01-01).

A genome with a doubtful-identity warning from NCBI (unverified source organism, contaminated, chimeric) is dropped by
scripts/reference_gate.py even when it is the last genome of its species. Before that, this check classifies each such
last genome (the gate's --out-rescue-candidates) against the reference index with its own genome hidden:

  GmG's genus call equals the genus of the label   keep (marked in the index; the species itself cannot be confirmed)
    ... but the genome is `contaminated` and GmG flags mixture_suspected   drop
  GmG calls another genus                          drop; proposal `suppress` (PopSeq suppression list), or `relabel` when
                                                   the called genus is in the label's family (--meta): more likely a genus
                                                   split than a wrong deposit (e.g. Kazachstania -> Arxiozyma), so a PopSeq
                                                   curated_species fix
  the label has no genus (uncultured X, X sp. above genus)   drop, no proposal: nothing to confirm
  no genus call                                    drop (no evidence either way; the default for doubtful identity is drop)

usage:
  reference_rescue.py sheet CANDIDATES.tsv OUT_SHEET.tsv [--genomes DIR] [--paths FILE]
      sample sheet for `gmg run --exclude-level self` (id, path, ref); genomes are DIR/<id>.fa.gz
  reference_rescue.py verdict CANDIDATES.tsv RESULTS.tsv OUT_RESCUE.tsv [--meta META.tsv] [--decided YYYY-MM-DD]
      verdicts from GmG's results.tsv; with --meta (id, family, genus), each reason also says how many other genomes of the
      label's genus the index has (0 means GmG could not have confirmed the genus), and families tell suppress from relabel

OUT_RESCUE.tsv (committed as data/reference_gate_rescue.tsv) has id, verdict, reason, decided, then species, genus,
warnings, call_genus, top_hit, top_hit_species, ani, proposal (suppress, relabel or empty). Standard library only.
"""
import argparse
import collections
import csv
import datetime
import sys
from pathlib import Path

OUT_COLS = ["id", "verdict", "reason", "decided", "species", "genus", "warnings", "call_genus", "top_hit",
            "top_hit_species", "ani", "proposal"]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verdict(cand, res, genus_refs=None, family_of=None):
    """cand: candidates row; res: results.tsv row or None; genus_refs: other genomes of the label's genus, or None;
    family_of: genus -> family. Returns (verdict, reason, proposal)."""
    g, ws = cand["genus"], cand["warnings"]
    extra = "" if genus_refs is None else f"; {genus_refs} other genomes of {g} in the index"
    if res is None or res.get("status") == "error":
        return "drop", "no result" + extra, ""
    call = res.get("call_genus", "")
    flags = set(filter(None, res.get("qc_flags", "").split(",")))
    hit = f"top hit {res.get('top_hit', '')} {res.get('top_hit_species', '')}, ANI {res.get('ani', '')}"
    if not g:
        return "drop", f"the label has no genus (GmG: {call or 'no genus call'}; {hit})", ""
    if not call:
        return "drop", f"no genus call ({res.get('withheld', '')}; {hit})" + extra, ""
    if call != g:
        fam = (family_of or {}).get(g, "")
        if fam and fam == (family_of or {}).get(call, ""):
            return "drop", f"genus call {call}, label {g}, both {fam}: likely a genus split ({hit})" + extra, "relabel"
        return "drop", f"genus call {call}, label {g} ({hit})" + extra, "suppress"
    if "contaminated" in ws and "mixture_suspected" in flags:
        return "drop", f"genus call {call} but mixture_suspected ({res.get('second_taxon', '')}; {hit})" + extra, ""
    return "keep", f"genus call {call} matches the label ({hit})" + extra, ""


def cmd_sheet(a):
    cands = read_tsv(a.candidates)
    if a.paths:
        paths = {Path(p.strip()).name.split(".fa")[0]: p.strip() for p in open(a.paths) if p.strip()}
        path_of = paths.get
    else:
        def path_of(gid):
            p = Path(a.genomes) / f"{gid}.fa.gz"
            return str(p) if p.is_file() and p.stat().st_size > 0 else None
    rows, missing = [], []
    for c in cands:
        p = path_of(c["id"])
        (rows.append({"id": c["id"], "path": p, "ref": c["id"]}) if p else missing.append(c["id"]))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "path", "ref"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} candidates in the sheet; {len(missing)} without a genome file: {' '.join(missing[:10])}", file=sys.stderr)


def cmd_verdict(a):
    cands = read_tsv(a.candidates)
    res = {r["query_id"]: r for r in read_tsv(a.results)}
    genus_n, family_of = None, {}
    if a.meta:
        meta = read_tsv(a.meta)
        genus_n = collections.Counter(r.get("genus", "") for r in meta)
        fams = collections.defaultdict(collections.Counter)
        for r in meta:
            if r.get("genus") and r.get("family"):
                fams[r["genus"]][r["family"]] += 1
        family_of = {g: c.most_common(1)[0][0] for g, c in fams.items()}
    decided = a.decided or datetime.date.today().isoformat()
    out = []
    for c in cands:
        r = res.get(c["id"])
        refs = None if genus_n is None else genus_n[c["genus"]] - 1
        v, why, prop = verdict(c, r, refs, family_of)
        r = r or {}
        out.append({"id": c["id"], "verdict": v, "reason": why, "decided": decided, "species": c["species"],
                    "genus": c["genus"], "warnings": c["warnings"], "call_genus": r.get("call_genus", ""),
                    "top_hit": r.get("top_hit", ""), "top_hit_species": r.get("top_hit_species", ""),
                    "ani": r.get("ani", ""), "proposal": prop})
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=OUT_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    n = collections.Counter(o["verdict"] for o in out)
    print(f"{len(out)} candidates: keep {n['keep']}, drop {n['drop']} "
          f"(proposals: {sum(o['proposal'] == 'suppress' for o in out)} suppress, "
          f"{sum(o['proposal'] == 'relabel' for o in out)} relabel)", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sheet")
    s.add_argument("candidates")
    s.add_argument("out")
    s.add_argument("--genomes", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes")
    s.add_argument("--paths")
    v = sub.add_parser("verdict")
    v.add_argument("candidates")
    v.add_argument("results")
    v.add_argument("out")
    v.add_argument("--meta")
    v.add_argument("--decided")
    a = ap.parse_args(argv)
    {"sheet": cmd_sheet, "verdict": cmd_verdict}[a.cmd](a)


if __name__ == "__main__":
    main()
