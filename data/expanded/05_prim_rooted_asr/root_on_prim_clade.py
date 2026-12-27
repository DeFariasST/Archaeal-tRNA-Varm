#!/usr/bin/env python3

from Bio import Phylo
from pathlib import Path

INP = Path(
    "04_phylogeny/main_94sites/"
    "Leu_Ser_Prim_expanded_94sites.treefile"
)

OUT = Path(
    "05_prim_rooted_asr/"
    "Leu_Ser_Prim_expanded_94sites_PrimClade_rooted.treefile"
)

tree = Phylo.read(INP, "newick")

prim_tips = [
    x for x in tree.get_terminals()
    if x.name.startswith("Prim_tRNA_")
]

if len(prim_tips) != 2:
    raise SystemExit(
        f"ERROR: expected 2 Prim tips; found {len(prim_tips)}"
    )

# Find their clade BEFORE rerooting.
prim_mrca = tree.common_ancestor(prim_tips)

prim_desc = {
    x.name
    for x in prim_mrca.get_terminals()
}

expected = {
    x.name
    for x in prim_tips
}

if prim_desc != expected:
    raise SystemExit(
        "ERROR: Prim MRCA is not an exclusive 2-tip clade"
    )

print("Prim clade confirmed before rerooting:")
for x in sorted(prim_desc):
    print(" ", x)

# Root using the whole Prim MRCA as one outgroup clade.
tree.root_with_outgroup(prim_mrca)

Phylo.write(tree, OUT, "newick")

print()
print("Rooted tree written to:")
print(OUT)

print()
print("Root children:", len(tree.root.clades))

for i, child in enumerate(tree.root.clades, 1):

    names = [
        x.name
        for x in child.get_terminals()
    ]

    print()
    print("ROOT CHILD", i)
    print("N =", len(names))
    print(
        "Prim =",
        sum(x.startswith("Prim_tRNA_") for x in names)
    )
    print(
        "Leu  =",
        sum("|Leu|" in x for x in names)
    )
    print(
        "Ser  =",
        sum("|Ser|" in x for x in names)
    )

    if len(names) <= 5:
        for x in names:
            print("   ", x)
