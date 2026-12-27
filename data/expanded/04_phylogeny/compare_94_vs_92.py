#!/usr/bin/env python3

from Bio import Phylo
from pathlib import Path

TREE94 = Path(
    "04_phylogeny/main_94sites/"
    "Leu_Ser_Prim_expanded_94sites.treefile"
)

TREE92 = Path(
    "04_phylogeny/sensitivity_92sites/"
    "Leu_Ser_Prim_expanded_92sites.treefile"
)


def classify(name):
    if name.startswith("Prim_tRNA_"):
        return "Prim"
    if "|Leu|" in name:
        return "Leu"
    if "|Ser|" in name:
        return "Ser"
    return "Other"


def descendants(clade):
    return {t.name for t in clade.get_terminals()}


def node_label(clade):
    if clade.name is not None:
        return str(clade.name)
    if clade.confidence is not None:
        return str(clade.confidence)
    return "."


def summarize(tree, label):

    tips = {t.name for t in tree.get_terminals()}

    leu = {x for x in tips if classify(x) == "Leu"}
    ser = {x for x in tips if classify(x) == "Ser"}
    prim = {x for x in tips if classify(x) == "Prim"}

    print()
    print("=" * 70)
    print(label)
    print("=" * 70)

    print("Total tips:", len(tips))
    print("Leu:", len(leu))
    print("Ser:", len(ser))
    print("Prim:", len(prim))

    for groupname, group in [
        ("Prim", prim),
        ("Leu", leu),
        ("Ser", ser),
    ]:

        if not group:
            print(f"\n{groupname}: no tips")
            continue

        targets = [
            t for t in tree.get_terminals()
            if t.name in group
        ]

        mrca = tree.common_ancestor(targets)
        desc = descendants(mrca)

        intruders = desc - group
        missing = group - desc

        print()
        print(f"{groupname} MRCA descendants:", len(desc))
        print(f"{groupname} expected:", len(group))
        print(f"{groupname} intruders:", len(intruders))
        print(f"{groupname} missing:", len(missing))
        print(f"{groupname} monophyletic:",
              desc == group)
        print(f"{groupname} MRCA node label:",
              node_label(mrca))

        if intruders:
            print("First intruders:")
            for x in sorted(intruders)[:15]:
                print("   ", x)

    return tips


def split_set(tree):

    alltips = frozenset(
        t.name for t in tree.get_terminals()
    )

    N = len(alltips)
    splits = set()

    for clade in tree.find_clades(order="preorder"):

        if clade == tree.root:
            continue

        side = frozenset(
            t.name for t in clade.get_terminals()
        )

        other = alltips - side

        # exclude terminal/trivial splits
        if len(side) <= 1 or len(other) <= 1:
            continue

        # canonical representation of unrooted bipartition
        if len(side) < len(other):
            key = side
        elif len(other) < len(side):
            key = other
        else:
            key = min(
                side,
                other,
                key=lambda x: tuple(sorted(x))
            )

        splits.add(key)

    return splits


tree94 = Phylo.read(TREE94, "newick")
tree92 = Phylo.read(TREE92, "newick")

tips94 = summarize(tree94, "94 SITES")
tips92 = summarize(tree92, "92 SITES")

print()
print("=" * 70)
print("TOPOLOGY COMPARISON")
print("=" * 70)

print("Identical taxon sets:", tips94 == tips92)

if tips94 == tips92:

    s94 = split_set(tree94)
    s92 = split_set(tree92)

    shared = s94 & s92
    only94 = s94 - s92
    only92 = s92 - s94

    rf = len(only94) + len(only92)

    N = len(tips94)
    max_rf = 2 * (N - 3)

    print("94-site internal splits:", len(s94))
    print("92-site internal splits:", len(s92))
    print("Shared splits:", len(shared))
    print("Only in 94-site tree:", len(only94))
    print("Only in 92-site tree:", len(only92))
    print("Robinson-Foulds distance:", rf)
    print("Maximum RF for binary trees:", max_rf)
    print(
        "Normalized RF:",
        f"{rf/max_rf:.6f}"
    )
