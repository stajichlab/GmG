#!/usr/bin/env python3
"""Rebuild the lineage columns of a post-freeze truth table for the same genomes (issue #290).

usage: relabel_post_freeze.py OLD_META.tsv POPSEQ_ASSEMBLIES.csv.gz TAXDUMP_DIR REF_META.tsv OUT_META.tsv
                              [--curated ASSEMBLY_LABELS.csv.gz] [--suppressed SUPPRESSED.csv.gz] [--report OUT.md]

The genome set and the columns release, level, n50 and total_len are kept from OLD_META (the selection of
select_post_freeze.py). Everything else is rebuilt:
  - taxid from PopSeq (`tax_id` of `catalog/kingdom/fungi_assemblies.csv.gz`), the metadata source of truth; a genome
    PopSeq lacks keeps its old taxid;
  - lineage from TAXDUMP_DIR (rankedlineage.dmp, with nodes.dmp beside it) through scripts/rankedlineage.py, which gives
    species-rank taxids their species (#221) and blanks placeholder names (sp., cf., aff., nr.);
  - species from PopSeq's `curated_species` (`catalog/labels/assembly_labels.csv.gz`) where there is one, as spec 009
    says consumers should; the genus then follows the curated name's first word;
  - genomes in PopSeq's `catalog/labels/suppressed_assemblies.csv.gz` (--suppressed: untrusted sources, #303) are
    dropped from the table: their labels are not truth;
  - species_in_bfd / genus_in_bfd against REF_META (columns 7 and 8 are genus and species), as select_post_freeze.py does with
    bfd_meta.tsv. To rescore runs, give the metadata of the index they were run on, so the flags match its references.

A table select_post_freeze.py wrote before #247 has no species for species-rank taxids; this rebuilds it without the
inputs of the original selection (fungi_all.tsv), which are not needed because the genome set does not change.
"""
import argparse
import collections
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
from rankedlineage import is_placeholder, load_lineage  # noqa: E402

COLS = ["id", "taxid", "phylum", "class", "order", "family", "genus", "species", "species_in_bfd", "genus_in_bfd",
        "release", "level", "n50", "total_len"]
RANKS = ["phylum", "class", "order", "family", "genus", "species"]


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def base_acc(acc):
    """GCA_000001985.1_ASM… -> GCA_000001985.1"""
    p = acc.split("_")
    return "_".join(p[:2]) if len(p) >= 2 else acc


def read_popseq_taxids(path):
    with _open(path) as f:
        return {r["assembly_accession"]: r["tax_id"] for r in csv.DictReader(f) if r.get("tax_id")}


def read_curated(path):
    if not path:
        return {}
    with _open(path) as f:
        return {r["assembly_accession"]: r["curated_species"].strip() for r in csv.DictReader(f)
                if (r.get("curated_species") or "").strip()}


def read_bfd(path):
    rows = [l.split("\t") for l in open(path).read().splitlines()[1:]]
    return {r[7] for r in rows if len(r) > 7 and r[7]}, {r[6] for r in rows if len(r) > 6 and r[6]}


def relabel(old_rows, popseq_tax, lineage, curated, bfd_species, bfd_genera, suppressed=frozenset()):
    """Returns (new rows, stats Counter, list of per-genome changes (id, column, old, new))."""
    out, st, changes = [], collections.Counter(), []
    for r in old_rows:
        acc = base_acc(r["id"])
        if acc in suppressed:
            st["dropped: suppressed by PopSeq"] += 1
            changes.append((r["id"], "dropped (PopSeq suppressed)", r["species"], ""))
            continue
        taxid = popseq_tax.get(acc)
        if taxid is None:
            st["not in PopSeq, old taxid kept"] += 1
            taxid = r["taxid"]
        elif taxid != r["taxid"]:
            st["taxid changed"] += 1
            changes.append((r["id"], "taxid", r["taxid"], taxid))
        lin = lineage.get(taxid)
        if not lin:
            st["taxid not in taxdump, old lineage kept"] += 1
            new = {rk: r[rk] for rk in RANKS}
        else:
            new = {rk: lin["cls" if rk == "class" else rk] for rk in RANKS}
        cur = curated.get(acc, "")
        if cur and not is_placeholder(cur):
            if cur != new["species"]:
                st["species from PopSeq curated_species"] += 1
                changes.append((r["id"], "curated species", new["species"], cur))
            new["species"] = cur
            new["genus"] = cur.split()[0]
        for rk in RANKS:
            if new[rk] != r[rk] and not (rk == "species" and cur):
                st[f"{rk} {'filled' if not r[rk] else ('blanked' if not new[rk] else 'changed')}"] += 1
        row = {"id": r["id"], "taxid": taxid, **new,
               "species_in_bfd": str(new["species"] != "" and new["species"] in bfd_species),
               "genus_in_bfd": str(new["genus"] != "" and new["genus"] in bfd_genera),
               "release": r["release"], "level": r["level"], "n50": r["n50"], "total_len": r["total_len"]}
        for c in ("species_in_bfd", "genus_in_bfd"):
            if row[c] != r[c]:
                st[f"{c} {r[c]} -> {row[c]}"] += 1
        out.append(row)
    st["genomes"] = len(out)
    st["genomes, before"] = len(old_rows)
    st["species named, before"] = sum(1 for r in old_rows if r["species"])
    st["species named, after"] = sum(1 for r in out if r["species"])
    return out, st, changes


def report_md(st, changes, args):
    lines = ["# Post-freeze truth table rebuilt (#290)", "",
             f"- old table: `{args.old}`", f"- PopSeq assemblies: `{args.popseq}`", f"- taxdump: `{args.taxdump}`",
             f"- curated species: `{args.curated or 'none'}`", f"- suppressed: `{args.suppressed or 'none'}`", "", "| count | value |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in sorted(st.items())]
    if changes:
        lines += ["", "## taxid, curated-species and suppression changes", "", "| genome | what | old | new |", "|---|---|---|---|"]
        lines += [f"| {g} | {w} | {o or '—'} | {n} |" for g, w, o, n in changes]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("old")
    ap.add_argument("popseq")
    ap.add_argument("taxdump")
    ap.add_argument("bfd")
    ap.add_argument("out")
    ap.add_argument("--curated")
    ap.add_argument("--suppressed")
    ap.add_argument("--report")
    args = ap.parse_args(argv)
    old = list(csv.DictReader(open(args.old), delimiter="\t"))
    lin_stats = collections.Counter()
    lineage = load_lineage(args.taxdump, lin_stats)
    bs, bg = read_bfd(args.bfd)
    supp = set()
    if args.suppressed:
        with _open(args.suppressed) as f:
            supp = {r["assembly_accession"] for r in csv.DictReader(f)}
    rows, st, changes = relabel(old, read_popseq_taxids(args.popseq), lineage, read_curated(args.curated), bs, bg, supp)
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for k, v in lin_stats.items():
        st[f"taxdump: {k}"] = v
    if args.report:
        open(args.report, "w").write(report_md(st, changes, args))
    print(dict(st))


if __name__ == "__main__":
    main()
