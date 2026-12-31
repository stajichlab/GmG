#!/usr/bin/env python3
"""F290: choose SPECIES_CLOSE_MARGIN, the margin of the flag `species_close_in_complex` (#290).

For every reference genome of a species complex (default FSSC, RAC, FOSC), classified with its own genome hidden
(`gmg run --exclude-level self --species-complexes TABLE`), the gap is the ANI of the top hit minus the ANI of the best
hit of another species of the same complex (`qc.species_close.ani_gap`). The script reports its distribution by whether
the species gmg names is the genome's label, under the NCBI label and under PopSeq's curated label. A margin that
separates wrong from right names, or that covers the wrong ones at a tolerable share of the right ones, is the one to use.

The species named is `guess.calls.species.taxon`, or the species vote when the species is not called (a collapsing
complex such as FOSC, or a threshold). The tables are printed twice: every genome with a species vote, and only those
with a species call (the flag is set only for these).

Subcommands:
  sheet  META TABLE OUT.tsv (--genomes DIR | --paths FILE) [--curated assembly_labels.csv.gz] [--codes FSSC,RAC,FOSC]
         sample sheet (id, path, ref) of the genomes whose NCBI or curated species is in one of the complexes.
         META: the metadata of the index (id, ..., species; data/external/bfd_meta.tsv). Genome files are
         DIR/<id>.fa.gz, or the lines of FILE (the id is the file name up to `.fa`).
  score  RESULTS.jsonl SHEET TABLE [--tsv GAPS.tsv] [--margins 0.0025,0.005,0.01,0.015,0.02]
         Markdown on stdout; GAPS.tsv has one row per genome.

Records made before schema 12 have no `qc.species_close`. The gap is then taken from the hits listed in the record
(`guess.hits`, at most 10 and by default 5), and is a lower bound (`censored`) when none of them is another species of
the complex. Such rows are counted apart; a run with a current build has none.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import re
import sys
from pathlib import Path

K = 21
CODES = "FSSC,RAC,FOSC"
MARGINS = "0.0025,0.005,0.01,0.015,0.02"
# crates/gmg-core/src/index.rs is_placeholder_species: provisional names are in no complex
PLACEHOLDER = re.compile(r"(^|\s)(sp|cf|aff|nr|spp)\.(\s|$)")
ACCESSION = re.compile(r"^(GC[AF]_\d+\.\d+)")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_table(path) -> dict:
    """species -> complex code (PopSeq catalog/labels/species_complexes.csv)."""
    with open(path, newline="") as fh:
        return {r["species"]: r["complex_code"] for r in csv.DictReader(fh) if r.get("complex_code")}


def load_curated(path) -> dict:
    """assembly accession -> curated species (PopSeq catalog/labels/assembly_labels.csv.gz; CSV or TSV, plain or .gz)."""
    raw = Path(path).read_bytes()
    text = (gzip.decompress(raw) if str(path).endswith(".gz") else raw).decode()
    sep = "\t" if "\t" in text.split("\n", 1)[0] else ","
    return {r["assembly_accession"]: r["curated_species"].strip()
            for r in csv.DictReader(text.splitlines(), delimiter=sep) if (r.get("curated_species") or "").strip()}


def code_of(species: str, table: dict) -> str:
    if not species or PLACEHOLDER.search(species):
        return ""
    return table.get(species, "")


def sheet_rows(meta, table, curated, codes, path_of):
    out, missing = [], 0
    for r in meta:
        gid, ncbi = r["id"], r.get("species", "")
        m = ACCESSION.match(gid)
        cur = curated.get(m.group(1), "") if m else ""
        nc, cc = code_of(ncbi, table), code_of(cur, table)
        if nc not in codes and cc not in codes:
            continue
        p = path_of(gid)
        if p is None:
            missing += 1
            continue
        out.append({"id": gid, "path": p, "ref": gid, "ncbi_species": ncbi, "ncbi_code": nc,
                    "curated_species": cur, "curated_code": cc})
    return out, missing


def cmd_sheet(a):
    table = load_table(a.table)
    curated = load_curated(a.curated) if a.curated else {}
    codes = set(a.codes.split(","))
    if a.paths:
        paths = {Path(p.strip()).name.split(".fa")[0]: p.strip() for p in open(a.paths) if p.strip()}
        path_of = paths.get
    else:
        def path_of(gid):
            p = Path(a.genomes) / f"{gid}.fa.gz"
            return str(p) if p.is_file() and p.stat().st_size > 0 else None
    out, missing = sheet_rows(read_tsv(a.meta), table, curated, codes, path_of)
    if not out:
        sys.exit(f"no genome of {sorted(codes)} in {a.meta}: does {a.table} list these complexes?")
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    c = collections.Counter(r["curated_code"] or r["ncbi_code"] for r in out)
    print(f"{len(out)} genomes ({dict(c.most_common())}); {missing} without a genome file; "
          f"{sum(bool(r['curated_species']) for r in out)} with a curated species", file=sys.stderr)


def gap_of(rec, named: str, table: dict):
    """(gap, other species, other ANI, source): source is `qc`, `hits` (older record) or `censored` (older record, no hit
    of another species of the complex among those listed: gap is a lower bound). gap None = no such hit within 0.1 ANI."""
    sc = (rec.get("qc") or {}).get("species_close")
    if sc is not None:
        return sc.get("ani_gap"), sc.get("other_species") or "", sc.get("other_ani"), "qc"
    if rec.get("schema_version", 0) >= 12:
        return None, "", None, "qc"
    g = rec["guess"]
    n, code = max(g.get("query_hashes") or 0, 1), code_of(named, table)
    top = (g.get("top") or {}).get("ani") or 0.0
    last = top
    for h in g.get("hits") or []:
        sp, last = h["lineage"][5], (h["shared"] / n) ** (1.0 / K)
        if sp != named and code and code_of(sp, table) == code:
            return max(top - last, 0.0), sp, last, "hits"
    return max(top - last, 0.0), "", None, "censored"


def outcome(named: str, label: str, table: dict) -> str:
    if not label:
        return "no label"
    if named == label:
        return "right"
    c = code_of(named, table)
    return "wrong, same complex" if c and c == code_of(label, table) else "wrong, other"


def per_genome(recs: dict, sheet: list, table: dict) -> list:
    rows = []
    for s in sheet:
        r = recs.get(s["id"])
        if r is None or not r.get("guess"):
            continue
        sp = r["guess"]["calls"]["species"]
        named = sp.get("taxon") or sp.get("vote") or ""
        if not named:
            continue
        cx = r["guess"].get("species_complex") or {}
        state = "called" if sp.get("taxon") else ("collapsed" if cx.get("collapsed") else "withheld")
        gap, other, other_ani, src = gap_of(r, named, table)
        rows.append({"id": s["id"], "named": named, "named_code": code_of(named, table), "state": state,
                     "top_ani": (r["guess"].get("top") or {}).get("ani"),
                     "gap": gap, "other_species": other, "other_ani": other_ani, "gap_source": src,
                     "ncbi_species": s["ncbi_species"], "ncbi_code": s["ncbi_code"],
                     "ncbi_outcome": outcome(named, s["ncbi_species"], table),
                     "curated_species": s["curated_species"], "curated_code": s["curated_code"],
                     "curated_outcome": outcome(named, s["curated_species"], table),
                     "flag": "species_close_in_complex" in (r.get("qc_flags") or [])})
    return rows


def quantile(xs: list, q: float) -> float:
    xs = sorted(xs)
    i = q * (len(xs) - 1)
    lo = int(i)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)


def summarize(rows: list, margins: list, title: str) -> str:
    out = [f"### {title}\n",
           "| complex | label | named species is | genomes | no other species within 0.1 | gap min | p05 | median | p95 | max | "
           + " | ".join(f"gap <= {m:g}" for m in margins) + " |",
           "|---|---|---|---|---|---|---|---|---|---|" + "---|" * len(margins)]
    groups = collections.defaultdict(list)
    for r in rows:
        for kind in ("ncbi", "curated"):
            if r[f"{kind}_code"]:
                groups[(r[f"{kind}_code"], kind, r[f"{kind}_outcome"])].append(r)
    for (code, kind, oc), rs in sorted(groups.items()):
        exact = [r["gap"] for r in rs if r["gap"] is not None and r["gap_source"] != "censored"]
        none = sum(r["gap"] is None for r in rs)
        qs = [f"{quantile(exact, q):.4f}" for q in (0, 0.05, 0.5, 0.95, 1)] if exact else [""] * 5
        le = [f"{sum(g <= m for g in exact)}" for m in margins]
        out.append(f"| {code} | {kind} | {oc} | {len(rs)} | {none} | " + " | ".join(qs + le) + " |")
    cens = sum(r["gap_source"] == "censored" for r in rows)
    if cens:
        out.append(f"\n{cens} genomes have a lower bound only (record without `qc.species_close`, no hit of another "
                   "species of the complex among the listed hits); they are in `genomes` and in no other column.")
    return "\n".join(out) + "\n"


def cmd_score(a):
    table = load_table(a.table)
    with open(a.results) as fh:
        recs = {r["id"]: r for r in map(json.loads, fh)}
    sheet = read_tsv(a.sheet)
    rows = per_genome(recs, sheet, table)
    margins = [float(m) for m in a.margins.split(",")]
    print(f"## {a.results}\n\n{len(sheet)} genomes in the sheet, {len(recs)} records, {len(rows)} with a species vote. "
          "The gap is the ANI of the top hit minus the ANI of the best hit of another species of the same complex; "
          "`gap <= m` counts the genomes a margin m would flag.\n")
    print(summarize(rows, margins, "Every genome with a species vote"))
    print(summarize([r for r in rows if r["state"] == "called"], margins,
                    "Genomes with a species call (the flag applies to these)"))
    pairs = collections.Counter((r["curated_species"] or r["ncbi_species"], r["named"]) for r in rows
                                if (r["curated_outcome"] if r["curated_species"] else r["ncbi_outcome"]).startswith("wrong"))
    print("### Wrong names (label: curated, else NCBI)\n\n| label | named | genomes |\n|---|---|---|")
    for (lab, named), n in pairs.most_common(30):
        print(f"| {lab} | {named} | {n} |")
    if a.tsv:
        with open(a.tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0]) if rows else ["id"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("sheet")
    p.add_argument("meta"); p.add_argument("table"); p.add_argument("out")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--genomes"); g.add_argument("--paths")
    p.add_argument("--curated"); p.add_argument("--codes", default=CODES)
    p = sub.add_parser("score")
    p.add_argument("results"); p.add_argument("sheet"); p.add_argument("table")
    p.add_argument("--tsv"); p.add_argument("--margins", default=MARGINS)
    a = ap.parse_args()
    {"sheet": cmd_sheet, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    main()
