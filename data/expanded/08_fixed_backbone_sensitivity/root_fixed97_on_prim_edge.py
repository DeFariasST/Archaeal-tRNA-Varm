#!/usr/bin/env python3

from Bio import Phylo
from pathlib import Path

INP = Path(
    "08_fixed_backbone_sensitivity/phylogeny/"
    "Leu_Ser_Prim_expanded_fixed97.treefile"
)

OUT = Path(
    "08_fixed_backbone_sensitivity/"
    "Leu_Ser_Prim_expanded_fixed97_PrimEdge_rooted_named.treefile"
)

tree = Phylo.read(INP, "newick")

before = tree.total_branch_length()

prim = [
    x for x in tree.get_terminals()
    if x.name.startswith("Prim_tRNA_")
]

if len(prim) != 2:
    raise SystemExit(
        f"ERROR: expected 2 Prim tips; found {len(prim)}"
    )

prim_mrca = tree.common_ancestor(prim)

desc = {
    x.name
    for x in prim_mrca.get_terminals()
}

expected = {
    x.name
    for x in prim
}

if desc != expected:
    raise SystemExit(
        "ERROR: Prim sequences are not an exclusive clade"
    )

edge = prim_mrca.branch_length or 0.0

tree.root_with_outgroup(
    prim_mrca,
    outgroup_branch_length=edge / 2.0
)

if len(tree.root.clades) != 2:
    raise SystemExit(
        f"ERROR: root has {len(tree.root.clades)} children"
    )

prim_child = None
modern_child = None

for c in tree.root.clades:

    names = [
        x.name
        for x in c.get_terminals()
    ]

    nprim = sum(
        x.startswith("Prim_tRNA_")
        for x in names
    )

    if len(names) == 2 and nprim == 2:
        prim_child = c

    elif len(names) == 136 and nprim == 0:
        modern_child = c

if prim_child is None:
    raise SystemExit("ERROR: Prim clade not identified")

if modern_child is None:
    raise SystemExit("ERROR: modern clade not identified")

tree.root.name = "ROOT_PRIM_MODERN"
prim_child.name = "PRIM_MRCA"
modern_child.name = "MODERN_MRCA"

Phylo.write(tree, OUT, "newick")

after = tree.total_branch_length()

print("Root children:", len(tree.root.clades))

for i, c in enumerate(tree.root.clades, 1):

    names = [
        x.name
        for x in c.get_terminals()
    ]

    print()
    print("ROOT CHILD", i)
    print("Node =", c.name)
    print("N =", len(names))
    print(
        "Prim =",
        sum(x.startswith("Prim_tRNA_") for x in names)
    )
    print(
        "Leu =",
        sum("|Leu|" in x for x in names)
    )
    print(
        "Ser =",
        sum("|Ser|" in x for x in names)
    )

print()
print("Branch length before:", before)
print("Branch length after :", after)
print("Difference          :", abs(before-after))
print()
print("Output:", OUT)
