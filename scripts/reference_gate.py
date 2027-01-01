#!/usr/bin/env python3
"""Reference gate for index builds (#303): which genomes of an index metadata table must not be built into an index.

usage: reference_gate.py META.tsv FUNGI_ASSEMBLIES.csv.gz SUPPRESSED.csv.gz OUT_EXCLUDED.txt
                         [--manual reports/label_audit/reference_exclusions.txt] [--policy data/reference_gate_policy.tsv]
                         [--rescued data/reference_gate_rescue.tsv] [--out-auto OUT_AUTO.txt] [--out-marks OUT_MARKS.tsv]
                         [--out-rescue-candidates OUT.tsv] [--report OUT.md]

Inputs from PopSeq (the metadata source of truth):
  FUNGI_ASSEMBLIES  catalog/kingdom/fungi_assemblies.csv.gz with NCBI's atypical flag (`is_atypical`, `atypical_warnings`,
                    from the Datasets genome report). The gate stops (exit 2) if the table has no `is_atypical` column, so
                    no index can be built without the check.
  SUPPRESSED        catalog/labels/suppressed_assemblies.csv.gz: assemblies from sources the owner decided not to trust
                    (rules in catalog/labels/suppressed_sources.csv; first: the Indian Biological Data Centre, GmG#303).

Matching (META `id` to PopSeq, which holds GenBank accessions): the exact accession; a RefSeq GCF_ id matches the GenBank
GCA_ of the same number and version (RefSeq copies the GenBank sequence); failing both, the same number at another version
("version differs": PopSeq's row is used and the genome is listed, to be replaced by PopSeq's version at the next build).
A genome PopSeq does not have at all is kept and listed.

Policy actions per atypical warning (owner decisions of 2027-01-01, #303):
  drop               doubtful identity (unverified source organism, contaminated, chimeric): always dropped, even the last
                     genome of a species, unless the rescue check keeps it (--rescued).
  drop_unless_last   doubtful assembly (length too small or too large, fragmented, low quality, misassembled, partial):
                     dropped, except that a species whose genomes would all be gone keeps one of them (fewest warnings, then
                     the first in META), marked.
  drop_no_rescue     always dropped, never a rescue candidate (hybrid: a hybrid genome does not help classify to one species).
  keep               kept.
A warning not in the policy is dropped and reported: a new kind of anomaly is not built in silently.

Rescue check: --out-rescue-candidates lists the identity-warning genomes whose species has no other genome left (id, species,
genus, warnings); scripts/reference_rescue.py classifies them with their own genome hidden and writes the verdicts
(data/reference_gate_rescue.tsv: id, verdict keep|drop, reason, decided). A `keep` verdict keeps the genome, marked.

Outputs: OUT_EXCLUDED gets every excluded id, one per line, ready for reseed_clusters.py; --out-auto only the PopSeq-derived
ones (suppressed or atypical), for builds that compare with and without the manual list; --out-marks the genomes kept
despite a warning (id, mark). The report lists every species that loses its last genome. Standard library only.
"""
import argparse
import collections
import csv
import gzip
import sys


def base_acc(i):
    p = i.split("_")
    return "_".join(p[:2]) if len(p) >= 2 else i


def _number(acc):
    """GCF_000001985.1 -> ('000001985', 1); None for anything else."""
    if not (acc.startswith("GCA_") or acc.startswith("GCF_")) or "." not in acc:
        return None
    num, _, ver = acc[4:].partition(".")
    return (num, int(ver)) if ver.isdigit() else None


class Lookup:
    """PopSeq rows by accession: exact, RefSeq twin (GCF_ -> GCA_ same version), then the same number at another version."""

    def __init__(self, rows):
        self.rows = rows
        self.by_number = collections.defaultdict(list)
        for acc in rows:
            n = _number(acc)
            if n:
                self.by_number[n[0]].append((n[1], acc))

    def find(self, acc):
        """(row, how) with how in exact, refseq_twin, version_differs; (None, None) when absent."""
        if acc in self.rows:
            return self.rows[acc], "exact"
        n = _number(acc)
        if n is None:
            return None, None
        twin = f"GCA_{n[0]}.{n[1]}"
        if twin in self.rows:
            return self.rows[twin], "refseq_twin"
        if self.by_number.get(n[0]):
            return self.rows[max(self.by_number[n[0]])[1]], "version_differs"
        return None, None


def read_policy(path):
    with open(path, newline="") as f:
        pol = {r["warning"].strip(): r["action"].strip() for r in csv.DictReader(f, delimiter="\t")}
    bad = {w: a for w, a in pol.items() if a not in ACTIONS}
    if bad:
        raise SystemExit(f"{path}: action must be one of {ACTIONS}: {bad}")
    return pol


ACTIONS = ("drop", "drop_no_rescue", "drop_unless_last", "keep")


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


def read_rescued(path):
    if not path:
        return {}
    with open(path, newline="") as f:
        rows = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
    bad = {i: r["verdict"] for i, r in rows.items() if r["verdict"] not in ("keep", "drop")}
    if bad:
        raise SystemExit(f"{path}: verdict must be keep or drop: {bad}")
    return rows


def gate(meta, popseq, suppressed, policy, manual, rescued=None):
    """meta: list of (id, species, genus). Returns a dict with excluded {id: [reasons]}, auto (PopSeq-derived ids), marks
    {id: mark}, candidates [(id, species, genus, warnings)], stats, unknown warnings, missing ids, version_differs ids."""
    rescued = rescued or {}
    look = Lookup(popseq)
    sup = Lookup(suppressed)
    excluded = collections.defaultdict(list)
    auto, unknown, missing, vdiff = set(), collections.Counter(), [], []
    st = collections.Counter()
    no_rescue = set()
    identity, assembly = {}, {}          # id -> warnings, for the atypical genomes of each kind not excluded otherwise
    for gid, _sp, _g in meta:
        acc = base_acc(gid)
        p, how = look.find(acc)
        s_row, _ = sup.find(acc)
        hard = False
        if s_row is not None:
            excluded[gid].append("suppressed: " + s_row.get("rule_ids", ""))
            auto.add(gid)
            st["suppressed"] += 1
            hard = True
        if gid in manual:
            excluded[gid].append("manual: reports/label_audit/reference_exclusions.txt")
            hard = True
        if p is None:
            missing.append(gid)
            continue
        st[f"matched: {how}"] += 1
        if how == "version_differs":
            vdiff.append(gid)
        if p.get("is_atypical") == "true":
            st["atypical"] += 1
            ws = [w.strip() for w in p.get("atypical_warnings", "").split(";") if w.strip()] or ["(no warning given)"]
            acts = {}
            for w in ws:
                act = policy.get(w)
                if act is None:
                    unknown[w] += 1
                    act = "drop"
                acts[w] = act
            hard_ws = [w for w, a in acts.items() if a in ("drop", "drop_no_rescue")]
            if any(a == "drop_no_rescue" for a in acts.values()):
                no_rescue.add(gid)
            soft_ws = [w for w, a in acts.items() if a == "drop_unless_last"]
            for w, a in acts.items():
                if a == "keep":
                    st[f"atypical kept: {w}"] += 1
            if hard_ws:
                if not hard:
                    identity[gid] = hard_ws + soft_ws
            elif soft_ws and not hard:
                assembly[gid] = soft_ws
        elif p.get("is_atypical", "") == "":
            st["no atypical status from NCBI"] += 1
    # species with no clean genome: any genome not excluded and without a drop / drop_unless_last warning
    clean = collections.Counter(sp for gid, sp, _ in meta if sp and gid not in excluded and gid not in identity and gid not in assembly)
    candidates = [(gid, sp, g, identity[gid]) for gid, sp, g in meta
                  if gid in identity and gid not in no_rescue and sp and clean[sp] == 0]
    marks = {}
    for gid, ws in identity.items():
        v = None if gid in no_rescue else rescued.get(gid)
        if v and v["verdict"] == "keep":
            marks[gid] = f"rescued ({v.get('reason', '')}); atypical: " + "; ".join(ws)
            st["atypical kept: rescued"] += 1
        else:
            excluded[gid].append("atypical: " + "; ".join(ws) + (f" (rescue: {v['reason']})" if v else ""))
            auto.add(gid)
    # a species left with only assembly-warning genomes keeps one of them
    alive = collections.Counter(sp for gid, sp, _ in meta if sp and gid not in excluded and gid not in assembly)
    kept_sp = set()
    order = sorted((len(assembly[gid]), i, gid, sp) for i, (gid, sp, _) in enumerate(meta) if gid in assembly)
    for _n, _i, gid, sp in order:
        if sp and alive[sp] == 0 and sp not in kept_sp:
            kept_sp.add(sp)
            marks[gid] = "last genome of its species; atypical: " + "; ".join(assembly[gid])
            st["atypical kept: last of species"] += 1
        else:
            excluded[gid].append("atypical: " + "; ".join(assembly[gid]))
            auto.add(gid)
    st["genomes"] = len(meta)
    st["not in PopSeq"] = len(missing)
    st["excluded, PopSeq-derived"] = len(auto)
    st["excluded, all"] = len(excluded)
    st["rescue candidates"] = len(candidates)
    return {"excluded": excluded, "auto": auto, "marks": marks, "candidates": candidates, "stats": st,
            "unknown": unknown, "missing": missing, "version_differs": vdiff}


def lost_species(meta, ids):
    n = collections.Counter(sp for _, sp, _ in meta if sp)
    gone = collections.Counter(sp for gid, sp, _ in meta if sp and gid in ids)
    return sorted(sp for sp, k in gone.items() if k == n[sp])


def report_md(g, meta, args):
    st, excluded = g["stats"], g["excluded"]
    by_reason = collections.Counter(r.split(":")[0] if not r.startswith("atypical") else r.split(" (rescue")[0]
                                    for rs in excluded.values() for r in rs)
    lost = lost_species(meta, set(excluded))
    lines = ["# Reference gate (#303)", "", f"- metadata: `{args.meta}`", f"- PopSeq assemblies: `{args.popseq}`",
             f"- PopSeq suppressed: `{args.suppressed}`", f"- policy: `{args.policy}`", f"- rescued: `{args.rescued or 'none'}`",
             f"- manual: `{args.manual or 'none'}`", "",
             "| count | value |", "|---|---|"] + [f"| {k} | {v} |" for k, v in sorted(st.items())]
    lines += ["", "| reason | genomes |", "|---|---|"] + [f"| {k} | {v} |" for k, v in by_reason.most_common()]
    if g["unknown"]:
        lines += ["", "**Atypical warnings not in the policy (dropped; add them to the policy):** " +
                  ", ".join(f"{w} ({n})" for w, n in g["unknown"].most_common())]
    lines += ["", f"## Species that lose their last genome ({len(lost)})", "", ", ".join(f"*{s}*" for s in lost) or "none"]
    lines += ["", f"## Kept despite a warning, marked ({len(g['marks'])})", ""] + [f"- {i}: {m}" for i, m in sorted(g["marks"].items())]
    lines += ["", f"## Rescue candidates ({len(g['candidates'])})", "",
              "Identity-warning genomes whose species has no other genome; `scripts/reference_rescue.py` checks them."]
    lines += ["", f"## Version differs from PopSeq ({len(g['version_differs'])}): replace with PopSeq's version at the next build", ""]
    lines += [f"- {i}" for i in g["version_differs"]]
    lines += ["", f"## Not in PopSeq at all ({len(g['missing'])}): kept", ""] + [f"- {i}" for i in g["missing"]]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("meta")
    ap.add_argument("popseq")
    ap.add_argument("suppressed")
    ap.add_argument("out")
    ap.add_argument("--manual")
    ap.add_argument("--policy", default="data/reference_gate_policy.tsv")
    ap.add_argument("--rescued", help="rescue verdicts (data/reference_gate_rescue.tsv)")
    ap.add_argument("--out-auto")
    ap.add_argument("--out-marks")
    ap.add_argument("--out-rescue-candidates")
    ap.add_argument("--report")
    args = ap.parse_args(argv)
    with open(args.meta, newline="") as f:
        meta = [(r["id"], r.get("species", ""), r.get("genus", "")) for r in csv.DictReader(f, delimiter="\t")]
    manual = {l.strip() for l in open(args.manual) if l.strip()} if args.manual else set()
    g = gate(meta, read_popseq(args.popseq), read_suppressed(args.suppressed), read_policy(args.policy), manual,
             read_rescued(args.rescued))
    excluded = g["excluded"]
    ids = [gid for gid, _, _ in meta if gid in excluded]
    open(args.out, "w").write("".join(i + "\n" for i in ids))
    if args.out_auto:
        open(args.out_auto, "w").write("".join(i + "\n" for i in ids if i in g["auto"]))
    if args.out_marks:
        open(args.out_marks, "w").write("id\tmark\n" + "".join(f"{i}\t{m}\n" for i, m in sorted(g["marks"].items())))
    if args.out_rescue_candidates:
        open(args.out_rescue_candidates, "w").write("id\tspecies\tgenus\twarnings\n" + "".join(
            f"{i}\t{sp}\t{gn}\t{'; '.join(ws)}\n" for i, sp, gn, ws in g["candidates"]))
    if args.report:
        open(args.report, "w").write(report_md(g, meta, args))
    print(dict(g["stats"]))
    if g["unknown"]:
        print("warning: atypical warnings not in the policy (dropped):", dict(g["unknown"]), file=sys.stderr)


if __name__ == "__main__":
    main()
