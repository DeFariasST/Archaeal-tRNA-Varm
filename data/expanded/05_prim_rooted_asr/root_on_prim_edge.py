from Bio import Phylo

inp = (
    "04_phylogeny/main_94sites/"
    "Leu_Ser_Prim_expanded_94sites.treefile"
)

out = (
    "05_prim_rooted_asr/"
    "Leu_Ser_Prim_expanded_94sites_PrimEdge_rooted_named.treefile"
)

tree = Phylo.read(inp, "newick")

prim = [
    x for x in tree.get_terminals()
    if x.name.startswith("Prim_tRNA_")
]

assert len(prim) == 2

prim_mrca = tree.common_ancestor(prim)

desc = {
    x.name for x in prim_mrca.get_terminals()
}

assert desc == {x.name for x in prim}

before = tree.total_branch_length()

edge = prim_mrca.branch_length or 0.0

tree.root_with_outgroup(
    prim_mrca,
    outgroup_branch_length=edge / 2.0
)

print("Root children:", len(tree.root.clades))

for i, c in enumerate(tree.root.clades, 1):

    names = [x.name for x in c.get_terminals()]

    print()
    print("ROOT CHILD", i)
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

# Name the two basal nodes
for c in tree.root.clades:

    names = [x.name for x in c.get_terminals()]

    nprim = sum(
        x.startswith("Prim_tRNA_")
        for x in names
    )

    if len(names) == 2 and nprim == 2:
        c.name = "PRIM_MRCA"

    elif len(names) == 136 and nprim == 0:
        c.name = "MODERN_MRCA"

tree.root.name = "ROOT_PRIM_MODERN"

Phylo.write(tree, out, "newick")

after = tree.total_branch_length()

print()
print("Branch length before:", before)
print("Branch length after :", after)
print("Difference          :", abs(before-after))
print()
print("Output:", out)
