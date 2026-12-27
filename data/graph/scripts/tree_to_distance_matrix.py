#!/usr/bin/env python3
"""
Gera matriz de distância entre todas as folhas de uma árvore Newick,
usando Bio.Phylo (Biopython).

Uso:
  python3 scripts/tree_to_distance_matrix.py <treefile> <out.tsv>
"""

import sys
from Bio import Phylo

if len(sys.argv) != 3:
    print("Uso: python3 tree_to_distance_matrix.py <treefile> <out.tsv>")
    sys.exit(1)

treefile = sys.argv[1]
outfile = sys.argv[2]

# Lê a árvore em formato Newick
tree = Phylo.read(treefile, "newick")

# Obtém lista de folhas (terminais)
leaves = tree.get_terminals()
names = [term.name for term in leaves]

# Cria dicionário folha -> objeto terminal
name_to_term = {term.name: term for term in leaves}

with open(outfile, "w") as f:
    # Cabeçalho
    f.write("id\t" + "\t".join(names) + "\n")
    # Linhas
    for a in names:
        row = [a]
        ta = name_to_term[a]
        for b in names:
            tb = name_to_term[b]
            d = tree.distance(ta, tb)
            row.append(f"{d:.6f}")
        f.write("\t".join(row) + "\n")

print(f"Matriz de distâncias salva em: {outfile}")
