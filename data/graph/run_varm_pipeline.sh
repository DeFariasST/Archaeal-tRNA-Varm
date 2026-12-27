#!/usr/bin/env bash

set -e

if [ $# -lt 1 ]; then
    echo "Uso: bash run_varm_pipeline.sh <fasta_file> [dist_threshold]"
    exit 1
fi

FASTA=$1
THR=${2:-0.15}  # threshold padrão = 0.15

# Nome-base sem caminho e sem extensão
NAME=$(basename "$FASTA")
NAME=${NAME%.fasta}

echo "=============================================================="
echo "   Pipeline para V-arm rodando em: $FASTA"
echo "   Nome-base detectado: $NAME"
echo "   Threshold evolutivo: $THR"
echo "=============================================================="

mkdir -p results/alignments results/tree results/networks

echo "[1] Rodando MAFFT..."
mafft --auto "$FASTA" > "results/alignments/${NAME}_mafft.fasta"

echo "[2] Construindo árvore com FastTree..."
FastTree -nt "results/alignments/${NAME}_mafft.fasta" \
    > "results/tree/${NAME}.tree"

echo "[3] Calculando matriz de distâncias evolutivas..."
python3 scripts/tree_to_distance_matrix.py \
    "results/tree/${NAME}.tree" \
    "results/tree/${NAME}_dist.tsv"

echo "[4] Gerando rede evolutiva (edges)..."
python3 scripts/evolutionary_network.py \
    "results/tree/${NAME}_dist.tsv" \
    "$THR" \
    "results/networks/${NAME}_evol"

echo "[5] Gerando tabela de nós a partir do FASTA original..."
python3 scripts/make_nodes_from_fasta.py \
    "$FASTA" \
    "results/networks/${NAME}_nodes_annot.tsv"

echo "=============================================================="
echo "   Pipeline concluído!"
echo "   Arquivos gerados:"
echo "      Alinhamento:        results/alignments/${NAME}_mafft.fasta"
echo "      Árvore:             results/tree/${NAME}.tree"
echo "      Matriz distâncias:  results/tree/${NAME}_dist.tsv"
echo "      Rede (edges):       results/networks/${NAME}_evol_edges.tsv"
echo "      Rede (nodes):       results/networks/${NAME}_nodes_annot.tsv"
echo "=============================================================="
echo "Importe no Cytoscape usando:"
echo "  - edges: results/networks/${NAME}_evol_edges.tsv"
echo "  - nodes: results/networks/${NAME}_nodes_annot.tsv (join em node_id = name)"
echo "=============================================================="
