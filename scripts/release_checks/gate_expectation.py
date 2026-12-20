#!/usr/bin/env python3
"""Shared-hash-plus-size expectation gate for low-ANI calls, fitted and tested on split halves (#227).

usage: gate_expectation.py OUT.md BENCH_log.tsv [BENCH_log2.tsv ...]
  env GMG_SCALED   scaled of the index the bench ran on (required; reference sizes are converted to base pairs)
  env GMG_DROP_DECOY_TOPS=meta_decoys.tsv   as in gate_by_hashes.py (use with indexes that hold decoys)

The fixed gate (gate_by_hashes.calls) is the base set. Candidate rules only remove calls from it:
  cap      keep a call when the reference size (n_hashes x scaled, in bp) is below a cap
  two-term keep a call when shared >= a + b * log10(reference bp / 1e8)   (a chance expectation that grows with reference size)
  ratio    keep a call when shared / (query hashes x reference hashes) >= c   (the chance-match ratio)

Each rule's parameters are chosen on one half of the queries (even row index), to keep the highest precision that still
keeps at least a target share of the base calls. The chosen parameters are then scored on the other half (odd row index).
The report gives, for each rank and each target share (90%, 75%), the held-out precision and call share of every rule,
against the held-out precision of the base gate. Nothing is adopted by this script.
"""
import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("gate_by_hashes", HERE / "gate_by_hashes.py")
gbh = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gbh)

RANKS = gbh.RANKS
TARGETS = [0.90, 0.75]
CAP_BP = [3e7, 5e7, 1e8, 2e8, 5e8, 1e9, np.inf]
TWO_A = [0, 5, 10, 15, 20, 30]
TWO_B = [0, 2, 5, 10]
RATIO_C = np.logspace(-8, -3, 21)


def rule_masks(sub, scaled):
    """Yield (rule name, parameter label, boolean mask over `sub`) for every candidate parameter."""
    ref_bp = sub["ref_hashes"] * scaled
    for cap in CAP_BP:
        yield "size cap", f"< {cap:.0e} bp" if np.isfinite(cap) else "none", (ref_bp < cap).to_numpy()
    lg = np.log10(ref_bp / 1e8)
    for a in TWO_A:
        for b in TWO_B:
            yield "two-term", f"shared >= {a} + {b}*log10(bp/1e8)", (sub["top_shared"] >= a + b * lg).to_numpy()
    ratio = sub["top_shared"] / (sub["query_hashes"] * sub["ref_hashes"])
    for c in RATIO_C:
        yield "ratio", f"shared/(q*R) >= {c:.1e}", (ratio >= c).to_numpy()


def choose(fit, scaled, target):
    """Best (highest-precision) candidate per rule that keeps >= target of the fit-half base calls."""
    n = len(fit)
    best = {}
    for name, label, mask in rule_masks(fit, scaled):
        kept = mask.sum()
        if n == 0 or kept == 0 or kept < target * n:
            continue
        prec = fit["correct"].to_numpy()[mask].mean()
        if name not in best or prec > best[name][1]:
            best[name] = (label, prec, mask_key(mask))
    return best


def mask_key(mask):
    return mask.tobytes()


def apply(sub, scaled, rule, label):
    for name, lab, mask in rule_masks(sub, scaled):
        if name == rule and lab == label:
            return mask
    raise KeyError((rule, label))


def evaluate(df, rank, scaled):
    base = gbh.calls(df, rank, gated=True).copy()
    base["_row"] = np.arange(len(base))
    fit = base[base["_row"] % 2 == 0]
    ev = base[base["_row"] % 2 == 1]
    lines = [f"### {rank}: fixed gate on the held-out half = {ev['correct'].mean():.3f} ({len(ev)} calls)", "",
             "| target share kept | rule | chosen on the fit half | fit precision | held-out calls kept | held-out precision |",
             "|---:|---|---|---:|---:|---:|"]
    for target in TARGETS:
        chosen = choose(fit.drop(columns="_row"), scaled, target)
        for rule in ("size cap", "two-term", "ratio"):
            if rule not in chosen:
                lines.append(f"| {int(target*100)}% | {rule} | (no candidate keeps {int(target*100)}%) | | | |")
                continue
            label, fprec, _ = chosen[rule]
            # re-derive the chosen mask on the eval half by label
            mask = apply(ev.drop(columns="_row"), scaled, rule, label)
            kept = mask.sum()
            evp = ev["correct"].to_numpy()[mask].mean() if kept else float("nan")
            lines.append(f"| {int(target*100)}% | {rule} | {label} | {fprec:.3f} | {kept/len(ev):.3f} | {evp:.3f} |")
    lines.append("")
    return lines


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    scaled = float(os.environ.get("GMG_SCALED", "0"))
    if scaled <= 0:
        sys.exit("set GMG_SCALED to the index's scaled value")
    out, paths = argv[1], argv[2:]
    df = gbh.load(paths)
    lines = ["# Shared-hash-plus-size expectation gate (#227)", "",
             f"Index scaled {int(scaled)}; queries {len(df)} from {len(paths)} file(s); "
             f"decoy best hits dropped: {'yes' if os.environ.get('GMG_DROP_DECOY_TOPS') else 'no'}.",
             "Parameters fitted on even-indexed calls, scored on odd-indexed calls.", ""]
    for rank in RANKS[:4]:
        lines += evaluate(df, rank, scaled)
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv)
