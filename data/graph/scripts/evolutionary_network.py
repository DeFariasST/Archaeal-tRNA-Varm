#!/usr/bin/env python3
"""
Gera rede de proximidade evolutiva a partir de uma matriz de distâncias
entre folhas da árvore (arquivo TSV).

Uso:
  python3 evolutionary_network.py <dist.tsv> <threshold> <out_prefix>

Saídas:
  - <out_prefix>_edges.tsv
  - <out_prefix>_nodes.tsv  (apenas new_id; vamos juntar com idmap depois)
"""

import sys

if len(sys.argv) != 4:
    print("Uso: python3 evolutionary_network.py <dist.tsv> <threshold> <out_prefix>")
    sys.exit(1)

distfile = sys.argv[1]
thr = float(sys.argv[2])
prefix = sys.argv[3]

# Ler matriz
with open(distfile) as f:
    header = f.readline().strip().split("\t")[1:]
    n = len(header)

    dist = {}
    for line in f:
        parts = line.strip().split("\t")
        a = parts[0]
        vals = list(map(float, parts[1:]))
        dist[a] = dict(zip(header, vals))

edges_file = prefix + "_edges.tsv"
nodes_file = prefix + "_nodes.tsv"

# Arestas
with open(edges_file, "w") as e:
    e.write("source\ttarget\tdistance\n")
    for i, a in enumerate(header):
        for j, b in enumerate(header):
            if j <= i:
                continue
            d = dist[a][b]
            if d <= thr:
                e.write(f"{a}\t{b}\t{d:.6f}\n")

# Nós simples (por enquanto só o ID curto)
with open(nodes_file, "w") as nout:
    nout.write("new_id\n")
    for a in header:
        nout.write(f"{a}\n")

print(f"Arestas: {edges_file}")
print(f"Nós:     {nodes_file}")
print(f"Threshold de distância evolutiva = {thr}")
