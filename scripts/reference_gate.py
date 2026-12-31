#!/usr/bin/env python3
"""Reference gate for index builds (#303): which genomes of an index metadata table must not be built into an index.

usage: reference_gate.py META.tsv FUNGI_ASSEMBLIES.csv.gz SUPPRESSED.csv.gz OUT_EXCLUDED.txt
                         [--manual reports/label_audit/reference_exclusions.txt] [--policy data/reference_gate_policy.tsv]
                         [--out-auto OUT_AUTO.txt] [--report OUT.md]

Inputs from PopSeq (the metadata source of truth):
  FUNGI_ASSEMBLIES  catalog/kingdom/fungi_assemblies.csv.gz with NCBI's atypical flag (`is_atypical`, `atypical_warnings`,
                    from the Datasets genome report). The gate stops (exit 2) if the table has no `is_atypical` column, so
                    no index can be built without the check.
  SUPPRESSED        catalog/labels/suppressed_assemblies.csv.gz: assemblies from sources the owner decided not to trust
                    (rules in catalog/labels/suppressed_sources.csv; first: the Indian Biological Data Centre, GmG#303).

A genome (META `id`, matched to PopSeq on its GCA accession with version) is excluded when it is
  - suppressed by PopSeq, or
  - atypical with a warning whose action is `drop` in the policy (a warning not in the policy is dropped and reported:
    a new kind of anomaly is not built in silently), or
  - listed in --manual (the label-audit exclusions).
OUT_EXCLUDED gets all of them, one id per line, ready for reseed_clusters.py; --out-auto only the PopSeq-derived ones
(suppressed or atypical), for builds that compare with and without the manual list. Genomes PopSeq does not have
(no longer in NCBI's assembly summary, usually suppressed or replaced at NCBI) are counted and listed in the report but
not excluded: that is still an owner decision. The report also lists every species that loses its last genome.
Standard library only.
"""
import argparse
import collections
import csv
import gzip
import sys


def base_acc(i):
    p = i.split("_")
    return "_".join(p[:2]) if len(p) >= 2 else i


def read_policy(path):
    with open(path, newline="") as f:
        pol = {r["warning"].strip(): r["action"].strip() for r in csv.DictReader(f, delimiter="\t")}
    bad = {w: a for w, a in pol.items() if a not in ("drop", "keep")}
    if bad:
        raise SystemExit(f"{path}: action must be drop or keep: {bad}")
    return pol


def read_popseq(path):
    with gzip.open(path, "rt", newline="") as f:
        r = csv.DictReader(f)
        if "is_atypical" not in (r.fieldnames or []):
            print(f"reference_gate: {path} has no is_atypical column: rebuild it with PopSeq "
                  "`popseq_assemblies.py atypical` / `add-atypical` before building an index", file=sys.stderr)
            sys.exit(2)
        return {row["assembly_accession"]: row for row in r}


def read_suppressed(path):
    with gzip.open(path, "rt", newline="") as f:
        return {r["assembly_accession"]: r for r in csv.DictReader(f)}


def gate(meta, popseq, suppressed, policy, manual):
    """meta: list of (id, species). Returns (excluded: {id: [reasons]}, auto: set of ids, stats, unknown warnings, missing ids)."""
    excluded = collections.defaultdict(list)
    auto, unknown, missing = set(), collections.Counter(), []
    st = collections.Counter()
    for gid, _sp in meta:
        acc = base_acc(gid)
        p = popseq.get(acc)
        if acc in suppressed:
            excluded[gid].append("suppressed: " + suppressed[acc].get("rule_ids", ""))
            auto.add(gid)
            st["suppressed"] += 1
        if p is None:
            missing.append(gid)
        else:
            if p.get("is_atypical") == "true":
                st["atypical"] += 1
                ws = [w.strip() for w in p.get("atypical_warnings", "").split(";") if w.strip()] or ["(no warning given)"]
                drop = []
                for w in ws:
                    act = policy.get(w)
                    if act is None:
                        unknown[w] += 1
                        act = "drop"
                    if act == "drop":
                        drop.append(w)
                    else:
                        st[f"atypical kept: {w}"] += 1
                if drop:
                    excluded[gid].append("atypical: " + "; ".join(drop))
                    auto.add(gid)
            elif p.get("is_atypical", "") == "":
                st["no atypical status from NCBI"] += 1
        if gid in manual:
            excluded[gid].append("manual: reports/label_audit/reference_exclusions.txt")
    st["genomes"] = len(meta)
    st["not in PopSeq"] = len(missing)
    st["excluded, PopSeq-derived"] = len(auto)
    st["excluded, all"] = len(excluded)
    return excluded, auto, st, unknown, missing


def lost_species(meta, ids):
    n = collections.Counter(sp for _, sp in meta if sp)
    gone = collections.Counter(sp for gid, sp in meta if sp and gid in ids)
    return sorted(sp for sp, k in gone.items() if k == n[sp])


def report_md(st, excluded, unknown, missing, meta, args):
    by_reason = collections.Counter(r.split(":")[0] if not r.startswith("atypical") else r for rs in excluded.values() for r in rs)
    lost = lost_species(meta, set(excluded))
    lost_missing = lost_species(meta, set(missing))
    lines = ["# Reference gate (#303)", "", f"- metadata: `{args.meta}`", f"- PopSeq assemblies: `{args.popseq}`",
             f"- PopSeq suppressed: `{args.suppressed}`", f"- policy: `{args.policy}`", f"- manual: `{args.manual or 'none'}`", "",
             "| count | value |", "|---|---|"] + [f"| {k} | {v} |" for k, v in sorted(st.items())]
    lines += ["", "| reason | genomes |", "|---|---|"] + [f"| {k} | {v} |" for k, v in by_reason.most_common()]
    if unknown:
        lines += ["", "**Atypical warnings not in the policy (dropped; add them to the policy):** " +
                  ", ".join(f"{w} ({n})" for w, n in unknown.most_common())]
    lines += ["", f"## Species that lose their last genome ({len(lost)})", "", ", ".join(f"*{s}*" for s in lost) or "none"]
    lines += ["", f"## Genomes not in PopSeq: {len(missing)} (not excluded; owner decision)", "",
              f"Species that would lose their last genome if these were dropped: {len(lost_missing)}."]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("meta")
    ap.add_argument("popseq")
    ap.add_argument("suppressed")
    ap.add_argument("out")
    ap.add_argument("--manual")
    ap.add_argument("--policy", default="data/reference_gate_policy.tsv")
    ap.add_argument("--out-auto")
    ap.add_argument("--report")
    args = ap.parse_args(argv)
    with open(args.meta, newline="") as f:
        meta = [(r["id"], r.get("species", "")) for r in csv.DictReader(f, delimiter="\t")]
    manual = {l.strip() for l in open(args.manual) if l.strip()} if args.manual else set()
    excluded, auto, st, unknown, missing = gate(meta, read_popseq(args.popseq), read_suppressed(args.suppressed),
                                                read_policy(args.policy), manual)
    ids = [gid for gid, _ in meta if gid in excluded]
    open(args.out, "w").write("".join(i + "\n" for i in ids))
    if args.out_auto:
        open(args.out_auto, "w").write("".join(i + "\n" for i in ids if i in auto))
    if args.report:
        open(args.report, "w").write(report_md(st, excluded, unknown, missing, meta, args))
    print(dict(st))
    if unknown:
        print("warning: atypical warnings not in the policy (dropped):", dict(unknown), file=sys.stderr)


if __name__ == "__main__":
    main()
