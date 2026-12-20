#!/usr/bin/env python3
"""Does call precision depend on the number of shared hashes and on the size of the reference hit? (#227)

usage: gate_by_hashes.py OUT.md BENCH_log.tsv [BENCH_log2.tsv ...]

Input is `gmg bench --mode log` output (leave-genus-out): one row per query with the top hit's shared-hash count,
containment in the reference, ANI, and per-rank vote/consistency. The reference hash count is recovered as
top_shared / containment_ref (containment_ref = shared / n_hashes of the reference genome), so no index is needed.

A call at rank r follows the fixed rule in `Thresholds::default()` (crates/gmg-core/src/call.rs): the top hit has at
least `min_shared[r]` shared hashes, its ANI is at least `min_ani[r]`, the vote is non-empty and its consistency is at
least `min_consistency[r]`. Precision = share of those calls whose vote equals the true taxon. Only phylum..family
are reported (genus and species are not answerable in leave-genus-out).

Output: a markdown report with
  1. precision and call count by shared-hash bin, for every rank (all calls that pass the ANI and vote gates, the
     shared-hash cut removed), so the dependence on shared hashes is visible at a fixed ANI;
  2. the same by reference-size bin;
  3. precision by shared-hash bin within an ANI band (0.70-0.80, 0.80-0.90, 0.90+), which separates chance hits from
     genuine weak matches.
The thresholds are the defaults in call.rs; keep them in sync when the defaults change.
"""
import os
import sys
import numpy as np
import pandas as pd

RANKS = ["phylum", "class", "order", "family"]
MIN_SHARED = {"phylum": 5, "class": 5, "order": 5, "family": 5}
MIN_ANI = {"phylum": 0.7109, "class": 0.7109, "order": 0.7109, "family": 0.7715}
MIN_CONS = {"phylum": 0.5, "class": 0.5, "order": 0.6, "family": 0.9}

SHARED_BINS = [5, 10, 20, 50, 100, 500, np.inf]
SHARED_LABELS = ["5-9", "10-19", "20-49", "50-99", "100-499", "500+"]
SIZE_BINS = [0, 500, 2000, 5000, 10000, 20000, np.inf]
SIZE_LABELS = ["<500", "500-1999", "2000-4999", "5000-9999", "10000-19999", "20000+"]
ANI_BANDS = [(0.7109, 0.80), (0.80, 0.90), (0.90, 1.01)]
ANI_LABELS = ["0.711-0.80", "0.80-0.90", "0.90+"]


def load(paths):
    frames = []
    for p in paths:
        df = pd.read_csv(p, sep="\t", dtype={"top_id": str})
        df["source"] = p
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    df = df[df["top_shared"] > 0].copy()
    # containment_ref is written with 5 decimals: its relative error is about 5e-6 / containment_ref, so the most precise
    # row for each reference genome gives its size (shared / containment_ref at the largest containment_ref seen for it).
    # Every row of the reference genome is then assigned that size, including rows with tiny containment.
    best = df[df["containment_ref"] > 0].sort_values("containment_ref", ascending=False).drop_duplicates("top_id")
    size = (best["top_shared"] / best["containment_ref"]).round().set_axis(best["top_id"])
    df["ref_hashes"] = df["top_id"].map(size)
    if df["ref_hashes"].isna().any():
        raise SystemExit("reference size unknown for some hits (containment_ref is zero in every row of a genome)")
    # GMG_DROP_DECOY_TOPS=meta_decoys.tsv removes queries whose best hit is a non-fungal decoy. `gmg bench` ranks without
    # the decoy re-call that `gmg classify` makes for distant decoy hits (crates/gmg-core/src/classify.rs), so these rows
    # are closer to what the bench measures than to what a user sees; the two runs of the report bracket the difference.
    decoys = os.environ.get("GMG_DROP_DECOY_TOPS")
    if decoys:
        ids = set(pd.read_csv(decoys, sep="\t", dtype=str)["id"])
        df = df[~df["top_id"].isin(ids)].copy()
    return df


def calls(df, rank, gated=True):
    """Rows where the rank would be called; `gated=False` drops the shared-hash cut only."""
    truth = df[f"{rank}_true"].fillna("")
    vote = df[f"{rank}_vote"].fillna("")
    ok = (
        (truth != "")
        & (vote != "")
        & (df["ani"] >= MIN_ANI[rank])
        & (df[f"{rank}_cons"] >= MIN_CONS[rank])
    )
    if gated:
        ok &= df["top_shared"] >= MIN_SHARED[rank]
    out = df[ok].copy()
    out["correct"] = (vote[ok] == truth[ok]).astype(int)
    return out


def table(sub, col, bins, labels):
    cut = pd.cut(sub[col], bins=bins, labels=labels, right=False)
    g = sub.groupby(cut, observed=False)["correct"]
    t = pd.DataFrame({"calls": g.size(), "precision": g.mean()})
    return t


def fmt(t):
    lines = ["| bin | calls | precision |", "|---|---:|---:|"]
    for name, row in t.iterrows():
        p = "" if pd.isna(row["precision"]) else f"{row['precision']:.3f}"
        lines.append(f"| {name} | {int(row['calls'])} | {p} |")
    return "\n".join(lines)


FRACTIONS = [1.0, 0.9, 0.75, 0.5]


def coverage(sub, score, fractions=FRACTIONS):
    """Precision of the top-K calls by `score` (higher first), for K = fraction x all baseline calls."""
    order = sub.assign(_s=score).sort_values("_s", ascending=False, kind="mergesort")
    n = len(order)
    out = {}
    for f in fractions:
        k = max(1, int(round(f * n)))
        top = order.iloc[:k]
        out[f] = (k, top["correct"].mean())
    return out


def coverage_table(sub):
    """Compare three orderings of the baseline calls at the same called fraction (#227)."""
    scores = {
        "ANI (current gate's ordering)": sub["ani"],
        "reference size, smaller first": -sub["ref_hashes"],
        "chance ratio shared/(query x reference)": sub["top_shared"] / (sub["query_hashes"] * sub["ref_hashes"]),
    }
    lines = ["| ordering | " + " | ".join(f"{int(f*100)}% of calls" for f in FRACTIONS) + " |",
             "|---|" + "---:|" * len(FRACTIONS)]
    for name, sc in scores.items():
        cov = coverage(sub, sc)
        lines.append(f"| {name} | " + " | ".join(f"{cov[f][1]:.3f} (n={cov[f][0]})" for f in FRACTIONS) + " |")
    return "\n".join(lines)


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    out, paths = argv[1], argv[2:]
    df = load(paths)
    lines = [f"# Call precision by shared hashes and reference size (#227)", "",
             f"Queries: {len(df)} (top hit present) from {', '.join(paths)}",
             f"Decoy best hits dropped: {'yes (GMG_DROP_DECOY_TOPS)' if os.environ.get('GMG_DROP_DECOY_TOPS') else 'no'}", ""]
    for rank in RANKS:
        sub = calls(df, rank, gated=False)
        lines += [f"## {rank}: gate without the shared-hash cut ({len(sub)} calls)", "",
                  "### by shared hashes", "", fmt(table(sub, "top_shared", SHARED_BINS, SHARED_LABELS)), "",
                  "### by reference size (hashes)", "", fmt(table(sub, "ref_hashes", SIZE_BINS, SIZE_LABELS)), ""]
        for (lo, hi), label in zip(ANI_BANDS, ANI_LABELS):
            band = sub[(sub["ani"] >= lo) & (sub["ani"] < hi)]
            lines += [f"### by shared hashes, ANI {label} ({len(band)} calls)", "",
                      fmt(table(band, "top_shared", SHARED_BINS, SHARED_LABELS)), ""]
        for (lo, hi), label in zip(ANI_BANDS, ANI_LABELS):
            band = sub[(sub["ani"] >= lo) & (sub["ani"] < hi)]
            lines += [f"### by reference size, ANI {label} ({len(band)} calls)", "",
                      fmt(table(band, "ref_hashes", SIZE_BINS, SIZE_LABELS)), ""]
        lines += ["### precision at the same called fraction, three orderings of the baseline calls", "",
                  coverage_table(sub), ""]
        big = sub["ref_hashes"] >= 10000
        lines += ["### shared hashes x reference size (>= 10000 hashes vs smaller), all ANI bands", "",
                  "| shared bin | ref < 10000: calls | precision | ref >= 10000: calls | precision |",
                  "|---|---:|---:|---:|---:|"]
        for lo, hi, label in zip(SHARED_BINS[:-1], SHARED_BINS[1:], SHARED_LABELS):
            cell = sub[(sub["top_shared"] >= lo) & (sub["top_shared"] < hi)]
            a, b = cell[~big[cell.index]], cell[big[cell.index]]
            pa = f"{a['correct'].mean():.3f}" if len(a) else ""
            pb = f"{b['correct'].mean():.3f}" if len(b) else ""
            lines.append(f"| {label} | {len(a)} | {pa} | {len(b)} | {pb} |")
        lines.append("")
        gated = calls(df, rank, gated=True)
        capped = [f"| {cap} | {len(c)} | {c['correct'].mean():.3f} |"
                  for cap in (5000, 10000, 20000)
                  for c in [gated[gated["ref_hashes"] < cap]] if len(c)]
        if capped:
            lines += ["Fixed rule plus a reference-size cap (hashes at this scaled):", "",
                      "| cap (ref < cap) | calls | precision |", "|---|---:|---:|"] + capped + [""]
        lines += [f"Fixed rule ({MIN_SHARED[rank]} shared hashes, ANI >= {MIN_ANI[rank]}, consistency >= {MIN_CONS[rank]}): "
                  f"{len(gated)} calls, precision {gated['correct'].mean():.3f}" if len(gated) else
                  f"Fixed rule: 0 calls", ""]
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv)
