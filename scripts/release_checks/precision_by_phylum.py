#!/usr/bin/env python3
"""Precision of the calls at fixed cutoffs, per phylum of the query (#224).

usage: precision_by_phylum.py THRESHOLDS.json [--min-n N] BENCH.tsv [BENCH2.tsv ...]     (env GMG_META = meta.tsv of the reference set)

THRESHOLDS.json has the same shape as the output of analyze_bench.py (min_ani, min_consistency per rank, six values each).
For each rank it prints the precision (correct among the calls made, per query) at those cutoffs for every phylum with at
least N answerable queries, next to the pool as a whole and the rest of the queries (every phylum but Ascomycota). The
pools match the calibration: species = loo + los, genus = los + log, family/order/class/phylum = log (GMG_POOLS=known uses
the known-pool mapping of analyze_bench.py). Rows with fewer than N queries are left out; the pool row is always printed.

Uses analyze_bench.py (same directory) for loading, the answerable rule and the precision definition.
"""
import argparse
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_bench as ab  # noqa: E402

RANKS = ab.RANKS


def pools_for(known):
    if known:
        return {"species": ["loo"], "genus": ["loo"], "family": ["los"], "order": ["los"], "class": ["los"], "phylum": ["los"]}
    return {"species": ["loo", "los"], "genus": ["los", "log"], "family": ["log"], "order": ["log"], "class": ["log"], "phylum": ["log"]}


def rows_for(d, thresholds, known=False, min_n=50):
    """Markdown lines: per rank, the cutoffs and the precision of the calls for each phylum."""
    pools = pools_for(known)
    out = []
    for i, r in enumerate(RANKS):
        min_ani, min_cons = thresholds["min_ani"][i], thresholds["min_consistency"][i]
        if min_ani > 1.0:
            out.append(f"\n### {r}\n\nno cutoff (rank withheld).\n")
            continue
        frames = [ab.rank_frame(d[d["mode"] == m], r) for m in pools[r] if (d["mode"] == m).any()]
        if not frames:
            out.append(f"\n### {r}\n\nno queries in its pool ({'+'.join(pools[r])}).\n")
            continue
        x = pd.concat(frames, ignore_index=True)
        x = x[x["answerable"] & x["voted"]]
        out.append(f"\n### {r} (min_ani {min_ani:.4f}, min_consistency {min_cons})\n")
        out.append("| phylum | queries | calls | precision | coverage |\n|---|---|---|---|---|")
        pool = ab.at_threshold(x, r, min_ani, min_cons)
        out.append(f"| all (pool) | {len(x)} | {pool['n'] if pool else 0} | {pool['precision_query']:.3f} | {pool['coverage']:.3f} |" if pool else f"| all (pool) | {len(x)} | 0 | - | - |")
        for ph, g in x.groupby("phylum_true"):
            if ph == "" or len(g) < min_n:
                continue
            res = ab.at_threshold(g, r, min_ani, min_cons)
            if res is None:
                out.append(f"| {ph} | {len(g)} | 0 | - | - |")
            else:
                out.append(f"| {ph} | {len(g)} | {res['n']} | {res['precision_query']:.3f} | {res['coverage']:.3f} |")
        asc = x["phylum_true"] == "Ascomycota"
        for label, g in (("Ascomycota", x[asc]), ("all other phyla", x[~asc])):
            res = ab.at_threshold(g, r, min_ani, min_cons) if len(g) else None
            if res:
                out.append(f"| **{label}** | {len(g)} | {res['n']} | **{res['precision_query']:.3f}** | {res['coverage']:.3f} |")
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("thresholds")
    p.add_argument("bench", nargs="+")
    p.add_argument("--min-n", type=int, default=50)
    a = p.parse_args(argv)
    with open(a.thresholds) as f:
        th = json.load(f)
    d = ab.load(a.bench)
    if ab.EXCLUDE:
        d = d[~d["id"].isin(ab.EXCLUDE)].reset_index(drop=True)
    ab.META = os.environ.get("GMG_META", ab.META)
    d = ab.add_answerable(d)
    known = os.environ.get("GMG_POOLS", "novel") == "known"
    lines = [f"# Precision by phylum at fixed cutoffs\n\nthresholds: `{os.path.basename(a.thresholds)}`; queries: {len(d)}; pools: {'known' if known else 'novel'}; rows with fewer than {a.min_n} queries left out.\n"]
    lines += rows_for(d, th, known=known, min_n=a.min_n)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
