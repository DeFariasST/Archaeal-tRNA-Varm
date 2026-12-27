#!/usr/bin/env python3

import csv
from collections import defaultdict, Counter
from Bio import SeqIO

ALIGNMENT = "01_alignment/Archaea_tRNA_Leu_Ser_Prim_QINSI.fasta"

OLD_MAPS = {
    "Leu": "../pipeline_phylogeny_asr/08_structural_interpretation/Leu_per_sequence_structural_map.tsv",
    "Ser": "../pipeline_phylogeny_asr/08_structural_interpretation/Ser_per_sequence_structural_map.tsv",
}

OUT_MAP = "03_structural_mapping/Leu_Ser_combined_per_sequence_structural_map.tsv"
OUT_CONS = "03_structural_mapping/Leu_Ser_combined_alignment_structural_consensus.tsv"
OUT_VAL = "03_structural_mapping/structural_projection_validation.txt"

# ---------------------------------------------------------
# 1. Load previous per-sequence structural annotations
# ---------------------------------------------------------

old = {}
old_headers = defaultdict(set)

for dataset, path in OLD_MAPS.items():
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        for row in reader:
            header = row["header"]
            pos = int(row["sequence_position"])

            old[(dataset, header, pos)] = row
            old_headers[dataset].add(header)

# ---------------------------------------------------------
# 2. Load new combined alignment
# ---------------------------------------------------------

records = list(SeqIO.parse(ALIGNMENT, "fasta"))

if not records:
    raise SystemExit("ERROR: combined alignment is empty")

aln_lengths = {len(r.seq) for r in records}

if len(aln_lengths) != 1:
    raise SystemExit(
        f"ERROR: sequences have different aligned lengths: {aln_lengths}"
    )

L = next(iter(aln_lengths))

# ---------------------------------------------------------
# 3. Project old sequence positions onto new columns
# ---------------------------------------------------------

projected = []

unmatched_headers = []
missing_positions = []
base_mismatches = []
modern_sequences = 0

# Maps sequence-position -> new alignment column
position_to_new_column = {}

for rec in records:

    header = rec.description
    seq = str(rec.seq).upper()

    if "|Leu|" in header:
        dataset = "Leu"
    elif "|Ser|" in header:
        dataset = "Ser"
    else:
        # Prim has no previous structural annotation
        continue

    modern_sequences += 1

    if header not in old_headers[dataset]:
        unmatched_headers.append((dataset, header))
        continue

    # First map every ungapped position of this sequence
    pos = 0
    local_map = {}

    for aln_site, base in enumerate(seq, start=1):
        if base == "-":
            continue

        pos += 1
        local_map[pos] = aln_site
        position_to_new_column[(dataset, header, pos)] = aln_site

    # Transfer annotation
    for sequence_position, new_alignment_site in sorted(local_map.items()):

        key = (dataset, header, sequence_position)

        if key not in old:
            missing_positions.append(
                (dataset, header, sequence_position, new_alignment_site)
            )
            continue

        row = old[key]

        new_base = seq[new_alignment_site - 1]
        old_base = row["base"].upper()

        if new_base != old_base:
            base_mismatches.append(
                (
                    dataset,
                    header,
                    sequence_position,
                    old_base,
                    new_base,
                    new_alignment_site,
                )
            )

        projected.append(
            {
                "dataset": dataset,
                "header": header,
                "anticodon": row["anticodon"],
                "sequence_position": sequence_position,
                "new_alignment_site": new_alignment_site,
                "base": new_base,
                "structural_region": row["structural_region"],
                "structural_coordinate": row["structural_coordinate"],
                "paired": row["paired"],
                "partner_sequence_position": row["partner_sequence_position"],
                "number_of_stems": row["number_of_stems"],
            }
        )

# ---------------------------------------------------------
# 4. Transfer paired-site positions to new alignment
# ---------------------------------------------------------

for row in projected:

    p = row["partner_sequence_position"]

    if p in ("", ".", "NA", "None"):
        row["partner_new_alignment_site"] = "."
        continue

    try:
        p = int(p)
    except ValueError:
        row["partner_new_alignment_site"] = "."
        continue

    key = (
        row["dataset"],
        row["header"],
        p,
    )

    row["partner_new_alignment_site"] = \
        position_to_new_column.get(key, ".")

# ---------------------------------------------------------
# 5. Write per-sequence projected map
# ---------------------------------------------------------

fields = [
    "dataset",
    "header",
    "anticodon",
    "sequence_position",
    "new_alignment_site",
    "base",
    "structural_region",
    "structural_coordinate",
    "paired",
    "partner_sequence_position",
    "partner_new_alignment_site",
    "number_of_stems",
]

with open(OUT_MAP, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(projected)

# ---------------------------------------------------------
# 6. Build column-by-column structural consensus
# ---------------------------------------------------------

by_site = defaultdict(list)

for row in projected:
    by_site[row["new_alignment_site"]].append(row)

with open(OUT_CONS, "w", newline="") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow(
        [
            "alignment_site",
            "Leu_annotated",
            "Ser_annotated",
            "all_annotated",
            "consensus_region",
            "region_support_fraction",
            "region_distribution",
            "Leu_consensus_region",
            "Leu_region_support",
            "Ser_consensus_region",
            "Ser_region_support",
            "consensus_coordinate",
            "coordinate_support_fraction",
        ]
    )

    for site in range(1, L + 1):

        rows = by_site.get(site, [])

        leu = [r for r in rows if r["dataset"] == "Leu"]
        ser = [r for r in rows if r["dataset"] == "Ser"]

        def consensus_region(rows):
            if not rows:
                return ".", 0.0, ""

            c = Counter(r["structural_region"] for r in rows)
            region, n = c.most_common(1)[0]

            dist = ";".join(
                f"{k}:{v}"
                for k, v in sorted(
                    c.items(),
                    key=lambda x: (-x[1], x[0])
                )
            )

            return region, n / len(rows), dist

        all_reg, all_support, all_dist = consensus_region(rows)
        leu_reg, leu_support, _ = consensus_region(leu)
        ser_reg, ser_support, _ = consensus_region(ser)

        if rows:
            cc = Counter(r["structural_coordinate"] for r in rows)
            coord, ncoord = cc.most_common(1)[0]
            coord_support = ncoord / len(rows)
        else:
            coord = "."
            coord_support = 0.0

        writer.writerow(
            [
                site,
                len(leu),
                len(ser),
                len(rows),
                all_reg,
                f"{all_support:.6f}",
                all_dist,
                leu_reg,
                f"{leu_support:.6f}",
                ser_reg,
                f"{ser_support:.6f}",
                coord,
                f"{coord_support:.6f}",
            ]
        )

# ---------------------------------------------------------
# 7. Validation report
# ---------------------------------------------------------

with open(OUT_VAL, "w") as out:

    out.write("Structural projection validation\n")
    out.write("===============================\n\n")

    out.write(f"Combined alignment length: {L}\n")
    out.write(f"Modern Leu+Ser sequences: {modern_sequences}\n")
    out.write(f"Projected residues: {len(projected)}\n\n")

    out.write(f"Unmatched headers: {len(unmatched_headers)}\n")
    for x in unmatched_headers[:20]:
        out.write("\t".join(map(str, x)) + "\n")

    out.write(f"\nMissing sequence positions: {len(missing_positions)}\n")
    for x in missing_positions[:20]:
        out.write("\t".join(map(str, x)) + "\n")

    out.write(f"\nBase mismatches: {len(base_mismatches)}\n")
    for x in base_mismatches[:20]:
        out.write("\t".join(map(str, x)) + "\n")

print("Structural projection completed.")
print(f"Alignment length: {L}")
print(f"Projected residues: {len(projected)}")
print(f"Unmatched headers: {len(unmatched_headers)}")
print(f"Missing positions: {len(missing_positions)}")
print(f"Base mismatches: {len(base_mismatches)}")
