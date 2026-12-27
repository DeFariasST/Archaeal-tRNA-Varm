#!/usr/bin/env python3

import csv
from collections import defaultdict
from Bio import SeqIO
from difflib import SequenceMatcher

MAP = (
    "03_alignments/02_structural_mapping/"
    "Leu_Ser_expanded_per_sequence_structural_map.tsv"
)

ALN = (
    "08_fixed_backbone_sensitivity/"
    "Archaea_tRNA_Leu_Ser_Prim_expanded_fixed97.fasta"
)

# Reconstruct the original mature sequence from the validated
# structural map.
pos = defaultdict(dict)

with open(MAP) as fh:
    r = csv.DictReader(fh, delimiter="\t")

    for row in r:
        h = row["header"]
        p = int(row["sequence_position"])
        b = row["base"].upper().replace("U", "T")
        pos[h][p] = b

reference = {}

for h, d in pos.items():
    reference[h] = "".join(
        d[p] for p in sorted(d)
    )

aligned = {}

for r in SeqIO.parse(ALN, "fasta"):
    if "|Leu|" not in r.description and "|Ser|" not in r.description:
        continue

    aligned[r.id] = (
        str(r.seq)
        .upper()
        .replace("U", "T")
        .replace("-", "")
        .replace(".", "")
    )

exact = 0
different = []

for h, ref in reference.items():

    aln = aligned.get(h)

    if aln is None:
        different.append(
            (h, len(ref), -1, "MISSING")
        )
        continue

    if ref == aln:
        exact += 1
    else:
        different.append(
            (h, len(ref), len(aln), "DIFFERENT")
        )

print("Modern structural sequences:", len(reference))
print("Exactly preserved:", exact)
print("Different/missing:", len(different))

print()
print("DIFFERENT SEQUENCES")

for h, lr, la, status in different:
    print(
        h,
        "reference_length=", lr,
        "fixed97_ungapped_length=", la,
        status
    )

    if status != "DIFFERENT":
        continue

    ref = reference[h]
    aln = aligned[h]

    sm = SequenceMatcher(
        None,
        ref,
        aln,
        autojunk=False
    )

    print()
    print("Non-identical alignment operations:")

    for tag, i1, i2, j1, j2 in sm.get_opcodes():

        if tag == "equal":
            continue

        print(
            f"{tag}: "
            f"reference {i1+1}-{i2} [{ref[i1:i2]}] "
            f"vs fixed {j1+1}-{j2} [{aln[j1:j2]}]"
        )

    print()
