# Archaeal tRNA V arms | Leu and Ser network

This archive preserves one combined Cytoscape network and its input node lists. Each node represents a record. Identical V-arm sequences can have different identifiers.

## Which dataset should I use?

| Family | Original TSV records | Cytoscape nodes | Absent from session |
|---|---:|---:|---:|
| Leu | 1,081 | 1,071 | 10 |
| Ser | 860 | 816 | 44 |
| Total | 1,941 | 1,887 | 54 |

Use [network.fasta](results/network.fasta) for the network and [all_records.fasta](results/all_records.fasta) for the full inventory. The TSVs have identical identifier sets. Every session sequence matches the annotation TSV exactly, including case. The [54 records absent from the session](results/absent_from_session.tsv) have no edges at the verified distance cutoff of 0.15.

## Explore the network

Open [LeuSerZachnetwork.cys](data/original/LeuSerZachnetwork.cys) in Cytoscape to recover the saved view. Alternatively, import [edges.tsv](results/edges.tsv) as a network using source and target, then join [nodes.tsv](results/nodes.tsv) using node_id against imported node names.

The graph contains 52,222 distinct unordered pairs, including 47,173 Leu–Leu, 5,003 Ser–Ser and [46 Leu–Ser links](results/Leu_Ser_links.tsv). It has 98 connected components when direction is ignored. The largest contains 500 Leu and 7 Ser records. Component numbers assigned here have no established correspondence to manuscript cluster labels.

## Reproduce the export

From the repository root on Linux, use Python 3.9 or later with the standard library and GNU sha256sum.

    sha256sum -c SHA256SUMS
    python3 scripts/export.py
    sha256sum -c SHA256SUMS

The [export script](scripts/export.py) reads the archived XGMML graph and joins Cytoscape tables by session identifiers. It checks identifier sets, sequence identity, unique keys, absence of self-loops and duplicate unordered pairs, and every node degree. It recomputes connected components ignoring direction. Other centrality statistics are copied from the session. The script targets this archive and its internal table IDs.

## Data dictionary

- [Original files](data/original/) include the unmodified session, Leu_Ser_combined_evol_nodes.tsv (new_id) and Leu_Ser_combined_nodes_annot.tsv (node_id, seq). Match by identifier because row order differs.
- [Inventory](results/inventory.tsv) gives counts by family from identifier prefixes. FASTA headers retain original identifiers and sequence case is unchanged.
- nodes.tsv contains the identifier, family, sequence, session node ID, component and saved Cytoscape statistics. Degree counts incident edges.
- edges.tsv preserves endpoint order, distance, EdgeBetweenness, session edge ID and the XGMML cy_directed flag. Session IDs are local to this archive. The graph stores directed flags even though the saved node statistics describe undirected edges. Endpoint order does not establish evolutionary direction.
- [Components](results/components.tsv) gives counts by family for each connected component, numbered by decreasing size. Ties follow discovery order starting at highest degree and then lexicographic ID.

## Scope and provenance

The [graph inputs](../data/graph) contain the alignment, tree, distance matrix and original edge list. The repository check applies the inclusive threshold 0.15 to the upper triangle and verifies every retained edge against both lists.
