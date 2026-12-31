#!/usr/bin/env python3
"""Read NCBI rankedlineage.dmp into {taxid: {species, genus, family, order, cls, phylum}} (issue #221).

rankedlineage.dmp columns: tax_id | tax_name | species | genus | family | order | class | phylum | kingdom | superkingdom.
Each rank column holds the name of the node's *ancestor* at that rank, so it is empty when the node itself is at that
rank: for a species-rank taxid the species name is in tax_name and the species column is empty; for a genus-rank taxid
the genus name is in tax_name. Reading the species column alone drops the species for every species-rank taxid.

Rank of the node itself:
  - from nodes.dmp when it is given (exact, any rank of phylum .. species);
  - otherwise a fallback for species only: species column empty, genus column set and tax_name starting with
    "<genus> " -> the node is a species. Without nodes.dmp a genus-rank (or higher) taxid keeps its own rank blank.
Placeholder species names (sp., cf., aff., nr.) and hybrid names (A x B) are set to "" and counted in the returned stats.

usage as a script (prints the parse of a few taxids, for checks):
  rankedlineage.py RANKEDLINEAGE.dmp [NODES.dmp] TAXID ...
"""
import collections, os, sys

FIELDS = ["species", "genus", "family", "order", "cls", "phylum"]  # columns 2..7 of rankedlineage.dmp
NODE_RANK = {"species": "species", "genus": "genus", "family": "family", "order": "order", "class": "cls", "phylum": "phylum"}
PLACEHOLDERS = {"sp.", "cf.", "aff.", "nr.", "spp."}
HYBRID_MARKS = {"x", "\u00d7"}  # 'A x B' and 'A × B' hybrid names (#290): not a species a classifier can call


def is_placeholder(species):
    """True for names like 'Candida sp. X1', 'Fusarium cf. solani', 'Aspergillus aff. niger', and for hybrid names such as
    'Cryptococcus neoformans x Cryptococcus deneoformans' (owner decision in #290: a hybrid has no species in the truth table)."""
    return any(w in PLACEHOLDERS or w in HYBRID_MARKS for w in species.split()[1:])


def read_node_ranks(path):
    """{taxid(str): rank} from nodes.dmp."""
    out = {}
    with open(path) as fh:
        for line in fh:
            p = line.split("\t|\t")
            out[p[0].strip()] = p[2].strip()
    return out


def read_rankedlineage(path, nodes=None, stats=None):
    """Parse rankedlineage.dmp. nodes: optional path to nodes.dmp (or a {taxid: rank} dict).
    stats: optional Counter, filled with how many taxids got their own rank from tax_name, and placeholders blanked."""
    if isinstance(nodes, str):
        nodes = read_node_ranks(nodes)
    stats = stats if stats is not None else collections.Counter()
    lin = {}
    with open(path) as fh:
        for line in fh:
            f = [x.strip() for x in line.rstrip("\n").split("\t|")]
            if len(f) < 8:
                continue
            taxid, tax_name = f[0], f[1]
            l = dict(zip(FIELDS, f[2:8]))
            if nodes is not None:
                own = NODE_RANK.get(nodes.get(taxid, ""))
            elif not l["species"] and l["genus"] and tax_name.startswith(l["genus"] + " "):
                own = "species"
            else:
                own = None
            if own and not l[own]:
                l[own] = tax_name
                stats[f"{own} from tax_name"] += 1
            if l["species"] and is_placeholder(l["species"]):
                l["species"] = ""
                stats["placeholder species blanked"] += 1
            lin[taxid] = l
    return lin


def load_lineage(data_dir, stats=None):
    """rankedlineage.dmp from data_dir, with nodes.dmp beside it when present."""
    nodes = os.path.join(data_dir, "nodes.dmp")
    return read_rankedlineage(os.path.join(data_dir, "rankedlineage.dmp"), nodes if os.path.exists(nodes) else None, stats)


if __name__ == "__main__":
    args = sys.argv[1:]
    nodes = args.pop(1) if len(args) > 1 and args[1].endswith(".dmp") else None
    st = collections.Counter()
    lin = read_rankedlineage(args[0], nodes, st)
    for t in args[1:]:
        print(t, lin.get(t))
    print(dict(st))
