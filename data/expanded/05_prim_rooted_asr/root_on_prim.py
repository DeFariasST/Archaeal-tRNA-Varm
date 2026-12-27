#!/usr/bin/env python3

from Bio import Phylo
from copy import deepcopy
from pathlib import Path

INP = Path(
    "04_phylogeny/main_94sites/"
    "Leu_Ser_Prim_expanded_94sites.treefile"
)

OUT = Path(
    "05_prim_rooted_asr/"
    "Leu_Ser_Prim_expanded_94sites_Prim_rooted.treefile"
)

tree = Phylo.read(INP, "newick")

prim = [
    t for t in tree.get_terminals()
    if t.name.startswith("Prim_tRNA_")
]

if len(prim) != 2:
    raise SystemExit(
        f"ERROR: expected 2 Prim tips, found {len(prim)}"
    )

mrca_before = tree.common_ancestor(prim)
desc_before = {
    t.name for t in mrca_before.get_terminals()
}

if len(desc_before) != 2:
    raise SystemExit(
        "ERROR: Prim tips are not an exclusive clade "
        f"(MRCA contains {len(desc_before)} tips)"
    )

# Root on the branch subtending the Prim clade.
tree.root_with_outgroup(*prim)

Phylo.write(tree, OUT, "newick")

# Validate root architecture.
children = tree.root.clades

print("Prim tips:")
for x in prim:
    print(" ", x.name)

print()
print("Root children:", len(children))

for i, child in enumerate(children, start=1):

    tips = child.get_terminals()

    nprim = sum(
        t.name.startswith("Prim_tRNA_")
        for t in tips
    )

    nleu = sum("|Leu|" in t.name for t in tips)
    nser = sum("|Ser|" in t.name for t in tips)

    print(
        f"Child {i}: "
        f"tips={len(tips)} "
        f"Prim={nprim} "
        f"Leu={nleu} "
        f"Ser={nser}"
    )

print()
print("Rooted tree:", OUT)
