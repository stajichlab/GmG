#!/usr/bin/env python3
"""Summaries of the #222 and #223 validation runs, and the per-genus lines of #225.

usage:
  validation_summaries.py reps-baseline --reps-ids IDS --decoys DECOYS.tsv --meta-reps META_REPS.tsv --reps-bench DIR --baseline-bench DIR OUT.md
  validation_summaries.py exclusion --before RESULTS --after RESULTS --truth POST_FREEZE.meta.tsv --excluded IDS --groups GROUPS.tsv OUT.md
  validation_summaries.py genus --results RESULTS --truth POST_FREEZE.meta.tsv OUT.md

reps-baseline (#222)  The representatives index (its own queries) against the full index with only the representatives as
                      references (the fullreflist bench, `bench_reflist.sbatch`). Same queries on both sides: the representatives in the reps bench,
                      without decoys. Precision and called share per rank and bench mode (loo, los, log), answerable queries only
                      (analyze_bench.py's rule, counted on the representatives table).
exclusion (#223)      Post-freeze calls with and without the reference exclusions. Per rank: changed calls, by direction
                      (wrong to right, right to wrong, to or from no call), precision before and after, and the changed calls
                      attributed to the excluded genome that was the top hit before the change (GROUPS: id, group).
                      Verdict per rank: the exclusions helped only if wrong-to-right is at least twice right-to-wrong.
genus (#225)          Post-freeze precision per rank: all genomes (headline), each true genus weighted once (mean over genera
                      with at least one call), and without the largest genus.

Calls and truth are compared as names. An empty call is no call. With --complexes (PopSeq
catalog/labels/species_complexes.csv), a species call that differs from the truth but names a species of the same complex
(e.g. Fusarium falciforme for F. solani, Rhizopus arrhizus for R. delemar) is right at complex level: counted as right,
not as an error, and reported on its own line (owner decision in #290; GmG flags such calls species_close_in_complex).
"""
import argparse
import csv
import importlib.util
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RANKS = ["phylum", "class", "order", "family", "genus", "species"]


def _analyze_bench():
    spec = importlib.util.spec_from_file_location("analyze_bench", Path(__file__).with_name("analyze_bench.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_ids(path):
    return {l.strip() for l in open(path) if l.strip()}


def read_truth(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    return {r["id"]: {rk: r.get(rk, "") for rk in RANKS} for r in rows}


def read_results(path):
    """query_id -> {rank: call name ('' for no call)} plus top_hit."""
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        out[r["query_id"]] = {"calls": {rk: r.get(f"call_{rk}", "") for rk in RANKS}, "top_hit": r.get("top_hit", "")}
    return out


def read_complexes(path):
    """species -> complex_code from PopSeq species_complexes.csv; {} without a path."""
    if not path:
        return {}
    return {r["species"]: r["complex_code"] for r in csv.DictReader(open(path)) if r.get("complex_code")}


def score(call, truth_name, rank, complexes):
    """'right', 'complex' (species rank only: a different species of the same complex) or 'wrong'."""
    if call == truth_name:
        return "right"
    if rank == "species" and complexes and complexes.get(call) and complexes.get(call) == complexes.get(truth_name):
        return "complex"
    return "wrong"


def fmt(x, digits=3):
    return "-" if x is None or (isinstance(x, float) and pd.isna(x)) else f"{x:.{digits}f}"


# ---- #222 ----------------------------------------------------------------------

def reps_baseline_table(reps_ids, decoy_ids, meta_reps, reps_files, baseline_files):
    ab = _analyze_bench()
    ab.META = meta_reps
    ab.NC = None
    d_reps = ab.load(reps_files)
    d_base = ab.load(baseline_files)
    queries = set(d_reps["id"]) & (reps_ids - decoy_ids)
    out = {}
    for label, d in (("reps index", d_reps), ("full index, reps as references", d_base)):
        d = d[d["id"].isin(queries)].reset_index(drop=True)
        d = ab.add_answerable(d)
        for mode in sorted(d["mode"].unique()):
            dm = d[d["mode"] == mode]
            for r in RANKS:
                x = ab.rank_frame(dm, r)
                a = x[x["answerable"]]
                called = a[a["voted"]]
                out[(mode, r, label)] = {
                    "n": len(a),
                    "called": len(called) / len(a) if len(a) else None,
                    "precision": called["vote_ok"].mean() if len(called) else None,
                }
    return out, len(queries)


def reps_baseline_md(table, n_queries):
    lines = ["# #222: representatives index against the full index with the same representatives as references", "",
             f"Queries: {n_queries} representative genomes (decoys and ids not in the index left out), the same on both sides. "
             "Bench mode loo, los and log; answerable queries only; each rank with the shipped default cutoffs.", ""]
    verdict = True
    for mode in ("loo", "los", "log"):
        lines += [f"## mode `{mode}`", "",
                  "| rank | n (answerable) | precision reps | precision full | difference (points) | called reps | called full |",
                  "|---|---|---|---|---|---|---|"]
        for r in RANKS:
            a = table.get((mode, r, "reps index"))
            b = table.get((mode, r, "full index, reps as references"))
            if not a or not b:
                continue
            diff = None if a["precision"] is None or b["precision"] is None else 100 * (a["precision"] - b["precision"])
            # only a drop counts: a higher precision on the representatives index is not a failure (decision in #222)
            # a rank with no answerable queries in this mode (log mode has no genus) is not scored, not a failure
            if r in RANKS[:5] and diff is not None and diff < -1.0:
                verdict = False
            lines.append(f"| {r} | {a['n']} | {fmt(a['precision'])} | {fmt(b['precision'])} | {fmt(diff, 2)} | "
                         f"{fmt(a['called'])} | {fmt(b['called'])} |")
        lines.append("")
    lines += ["## decision (rule agreed in #222)", "",
              ("No rank from phylum to genus in any mode drops more than 1 point below the baseline: keep the representatives index "
               "and document the difference." if verdict else
               "A drop of more than 1 point on some rank from phylum to genus in some mode: fit a representatives threshold set.")]
    return "\n".join(lines) + "\n"


# ---- #223 ----------------------------------------------------------------------

def exclusion_stats(before, after, truth, excluded_ids, groups, complexes=None):
    """Per rank: direction counts, precision before and after, and changed calls attributed to the top hit before.
    A complex-level species call (see score) counts as right; their number after is in complex_after."""
    out = {}
    for r in RANKS:
        counts = Counter()
        attr = Counter()
        prec = {"before": [0, 0], "after": [0, 0]}
        complex_after = 0
        for qid, t in truth.items():
            if qid not in before or qid not in after:
                continue
            truth_name = t[r]
            if not truth_name:
                continue
            cb = before[qid]["calls"][r]
            ca = after[qid]["calls"][r]
            kb = score(cb, truth_name, r, complexes) if cb else "none"
            ka = score(ca, truth_name, r, complexes) if ca else "none"
            complex_after += ka == "complex"
            sb = "right" if kb == "complex" else kb
            sa = "right" if ka == "complex" else ka
            if cb:
                prec["before"][0] += sb == "right"
                prec["before"][1] += 1
            if ca:
                prec["after"][0] += sa == "right"
                prec["after"][1] += 1
            if sb != sa:
                counts[f"{sb}->{sa}"] += 1
                hit = before[qid]["top_hit"]
                grp = groups.get(hit, "other") if hit in excluded_ids else "not excluded"
                attr[(f"{sb}->{sa}", grp)] += 1
        out[r] = {
            "counts": counts,
            "attr": attr,
            "prec_before": prec["before"][0] / prec["before"][1] if prec["before"][1] else None,
            "prec_after": prec["after"][0] / prec["after"][1] if prec["after"][1] else None,
            "called_before": prec["before"][1],
            "called_after": prec["after"][1],
            "complex_after": complex_after,
        }
    return out


def exclusion_md(stats, n_queries):
    lines = ["# #223: post-freeze calls with and without the 72 reference exclusions", "",
             f"Queries: {n_queries} post-freeze genomes, clean rebuild of the before and after indexes (same taxonomy, same sketches). "
             "Direction is against the truth table (NCBI lineage); no call is counted separately.", "",
             "| rank | called before | called after | precision before | precision after | wrong to right | right to wrong | to no call | from no call | verdict |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for r in RANKS:
        s = stats[r]
        c = s["counts"]
        w2r, r2w = c.get("wrong->right", 0), c.get("right->wrong", 0)
        if w2r + r2w == 0:
            verdict = "no changed calls"
        elif w2r >= 2 * r2w and w2r > 0:
            verdict = "helped"
        else:
            verdict = "no detectable help"
        to_none = c.get("right->none", 0) + c.get("wrong->none", 0)
        from_none = c.get("none->right", 0) + c.get("none->wrong", 0)
        lines.append(f"| {r} | {s['called_before']} | {s['called_after']} | {fmt(s['prec_before'])} | {fmt(s['prec_after'])} | "
                     f"{w2r} | {r2w} | {to_none} | {from_none} | {verdict} |")
    nc = stats["species"].get("complex_after", 0)
    if nc:
        lines += ["", f"Species: {nc} calls after are right at complex level only (a different species of the same complex, "
                  "PopSeq species_complexes.csv; counted as right, flagged `species_close_in_complex`)."]
    lines += ["", "## changed calls attributed to the excluded genome that was the top hit before the change", "",
              "| rank | direction | group | count |", "|---|---|---|---|"]
    for r in RANKS:
        for (direction, grp), n in sorted(stats[r]["attr"].items()):
            lines.append(f"| {r} | {direction} | {grp} | {n} |")
    lines += ["", "Groups: `43` = the label audit (reports/label_audit/exclude_ids.txt); `29` = 14 found by the truth-set "
              "leave-one-out run (#39) and 15 tier A/B genomes of the label hand-off report (reports/label_audit/upstream_report.md); "
              "`not excluded` = the top hit was not one of the 72."]
    return "\n".join(lines) + "\n"


# ---- #225 ----------------------------------------------------------------------

def genus_stats(results, truth, complexes=None):
    """Per rank: headline precision, mean precision over true genera (each weighted once), and without the largest genus.
    A complex-level species call (see score) counts as right; their number is in complex_level."""
    per_genus_count = Counter(t["genus"] for t in truth.values() if t["genus"])
    largest = per_genus_count.most_common(1)[0][0] if per_genus_count else None
    out = {}
    for r in RANKS:
        hit, called = 0, 0
        by_genus = defaultdict(lambda: [0, 0])
        hit_wo, called_wo = 0, 0
        complex_level = 0
        for qid, t in truth.items():
            if qid not in results or not t[r]:
                continue
            call = results[qid]["calls"][r]
            if not call:
                continue
            k = score(call, t[r], r, complexes)
            complex_level += k == "complex"
            ok = k != "wrong"
            called += 1
            hit += ok
            g = t["genus"]
            if g:
                by_genus[g][0] += ok
                by_genus[g][1] += 1
            if g != largest:
                called_wo += 1
                hit_wo += ok
        per = [h / n for h, n in by_genus.values() if n]
        out[r] = {
            "headline": hit / called if called else None,
            "called": called,
            "genus_weighted": sum(per) / len(per) if per else None,
            "genera": len(per),
            "without_largest": hit_wo / called_wo if called_wo else None,
            "largest": largest,
            "largest_n": per_genus_count.get(largest, 0),
            "complex_level": complex_level,
        }
    return out


def genus_md(stats):
    s0 = next(iter(stats.values()))
    lines = ["# #225: post-freeze precision with each genus weighted once, and without the largest genus", "",
             f"Largest genus: *{s0['largest']}* ({s0['largest_n']} genomes). Headline = all calls made; genus-weighted = mean over "
             "true genera with at least one call; without largest = all calls except that genus.", "",
             "| rank | headline precision | called | genus-weighted precision | genera | without largest genus |",
             "|---|---|---|---|---|---|"]
    for r in RANKS:
        s = stats[r]
        lines.append(f"| {r} | {fmt(s['headline'])} | {s['called']} | {fmt(s['genus_weighted'])} | {s['genera']} | "
                     f"{fmt(s['without_largest'])} |")
    nc = stats["species"].get("complex_level", 0)
    if nc:
        lines += ["", f"Species: {nc} of the calls are right at complex level only (a different species of the same complex, "
                  "PopSeq species_complexes.csv; counted as right, flagged `species_close_in_complex`)."]
    return "\n".join(lines) + "\n"


# ---- CLI -----------------------------------------------------------------------

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("reps-baseline")
    a.add_argument("--reps-ids", required=True)
    a.add_argument("--decoys", required=True)
    a.add_argument("--meta-reps", required=True)
    a.add_argument("--reps-bench", required=True)
    a.add_argument("--baseline-bench", required=True)
    a.add_argument("out")

    b = sub.add_parser("exclusion")
    b.add_argument("--before", required=True)
    b.add_argument("--after", required=True)
    b.add_argument("--truth", required=True)
    b.add_argument("--excluded", required=True)
    b.add_argument("--groups", required=True)
    b.add_argument("--complexes", help="PopSeq species_complexes.csv: same-complex species calls count as right (#290)")
    b.add_argument("out")

    c = sub.add_parser("genus")
    c.add_argument("--results", required=True)
    c.add_argument("--truth", required=True)
    c.add_argument("--complexes", help="PopSeq species_complexes.csv: same-complex species calls count as right (#290)")
    c.add_argument("out")

    args = p.parse_args(argv)
    if args.cmd == "reps-baseline":
        reps_ids = read_ids(args.reps_ids)
        decoy_ids = {r["id"] for r in csv.DictReader(open(args.decoys), delimiter="\t")}
        rb = sorted(Path(args.reps_bench).glob("bench_*.tsv"))
        fb = sorted(Path(args.baseline_bench).glob("bench_*.tsv"))
        table, n = reps_baseline_table(reps_ids, decoy_ids, args.meta_reps, [str(x) for x in rb], [str(x) for x in fb])
        Path(args.out).write_text(reps_baseline_md(table, n))
    elif args.cmd == "exclusion":
        groups = {}
        for line in open(args.groups):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0]:
                groups[parts[0]] = parts[1]
        stats = exclusion_stats(read_results(args.before), read_results(args.after), read_truth(args.truth),
                                read_ids(args.excluded), groups, read_complexes(args.complexes))
        Path(args.out).write_text(exclusion_md(stats, len(read_truth(args.truth))))
    elif args.cmd == "genus":
        stats = genus_stats(read_results(args.results), read_truth(args.truth), read_complexes(args.complexes))
        Path(args.out).write_text(genus_md(stats))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
