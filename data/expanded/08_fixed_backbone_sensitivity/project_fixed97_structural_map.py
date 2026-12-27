#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict, Counter
from Bio import SeqIO

BASE = Path("PROJECT_ROOT/Varmnew_expanded")

ALIGNMENT = (
    BASE /
    "08_fixed_backbone_sensitivity/"
    "Archaea_tRNA_Leu_Ser_Prim_expanded_fixed97.fasta"
)

OLDROOT = Path(
    "PROJECT_ROOT/archaea_trna_RefSeq_annotations_v4/"
    "results/analysis_01_validation/pipeline_phylogeny_asr/"
    "08_structural_interpretation"
)

NEWMAP = BASE / "03_alignments/02_structural_mapping"

MAP_SOURCES = {
    "Leu": [
        OLDROOT / "Leu_per_sequence_structural_map.tsv",
        NEWMAP / "Leu_new_per_sequence_structural_map.tsv",
    ],
    "Ser": [
        OLDROOT / "Ser_per_sequence_structural_map.tsv",
        NEWMAP / "Ser_new_per_sequence_structural_map.tsv",
    ],
}

OUT_MAP = (
    BASE /
    "08_fixed_backbone_sensitivity/Leu_Ser_fixed97_per_sequence_structural_map.tsv"
)

OUT_CONS = (
    BASE /
    "08_fixed_backbone_sensitivity/Leu_Ser_fixed97_alignment_structural_consensus.tsv"
)

OUT_VAL = (
    BASE /
    "08_fixed_backbone_sensitivity/structural_projection_validation_fixed97.txt"
)


# ------------------------------------------------------------
# 1. Load old + new per-sequence structural maps
# ------------------------------------------------------------

structural = {}
headers = defaultdict(set)

duplicate_keys = []

for dataset, paths in MAP_SOURCES.items():

    for path in paths:

        with open(path) as fh:

            reader = csv.DictReader(
                fh,
                delimiter="\t"
            )

            for row in reader:

                header = row["header"]
                pos = int(row["sequence_position"])

                key = (
                    dataset,
                    header,
                    pos
                )

                if key in structural:
                    duplicate_keys.append(key)

                structural[key] = row
                headers[dataset].add(header)


if duplicate_keys:
    raise SystemExit(
        f"ERROR: duplicate map keys: "
        f"{len(duplicate_keys)}"
    )


total_map_entries = len(structural)

print("Loaded structural map entries:", total_map_entries)
print("Leu mapped headers:", len(headers["Leu"]))
print("Ser mapped headers:", len(headers["Ser"]))


# ------------------------------------------------------------
# 2. Load expanded alignment
# ------------------------------------------------------------

records = list(
    SeqIO.parse(
        ALIGNMENT,
        "fasta"
    )
)

if not records:
    raise SystemExit("ERROR: alignment is empty")


lengths = {
    len(rec.seq)
    for rec in records
}

if len(lengths) != 1:
    raise SystemExit(
        f"ERROR: alignment lengths differ: {lengths}"
    )

L = next(iter(lengths))


# ------------------------------------------------------------
# 3. Project sequence positions onto expanded alignment
# ------------------------------------------------------------

projected = []

unmatched_headers = []
missing_positions = []
base_mismatches = []

modern_sequences = 0

position_to_column = {}

projected_keys = set()


for rec in records:

    header = rec.description
    seq = str(rec.seq).upper()

    if "|Leu|" in header:
        dataset = "Leu"

    elif "|Ser|" in header:
        dataset = "Ser"

    else:
        # Prim sequences have no modern structural map.
        continue


    modern_sequences += 1


    if header not in headers[dataset]:

        unmatched_headers.append(
            (
                dataset,
                header
            )
        )

        continue


    # Alignment column for each ungapped
    # position of this tRNA.
    pos = 0
    local_map = {}

    for aln_site, base in enumerate(
        seq,
        start=1
    ):

        if base == "-":
            continue

        pos += 1

        local_map[pos] = aln_site

        position_to_column[
            (
                dataset,
                header,
                pos
            )
        ] = aln_site


    for sequence_position, new_site in sorted(
        local_map.items()
    ):

        key = (
            dataset,
            header,
            sequence_position
        )

        if key not in structural:

            missing_positions.append(
                (
                    dataset,
                    header,
                    sequence_position,
                    new_site
                )
            )

            continue


        row = structural[key]

        new_base = seq[new_site - 1]
        expected_base = row["base"].upper()

        if new_base != expected_base:

            base_mismatches.append(
                (
                    dataset,
                    header,
                    sequence_position,
                    expected_base,
                    new_base,
                    new_site
                )
            )


        projected_keys.add(key)

        projected.append(
            {
                "dataset": dataset,
                "header": header,
                "anticodon": row["anticodon"],
                "sequence_position": sequence_position,
                "new_alignment_site": new_site,
                "base": new_base,
                "structural_region":
                    row["structural_region"],
                "structural_coordinate":
                    row["structural_coordinate"],
                "paired":
                    row["paired"],
                "partner_sequence_position":
                    row["partner_sequence_position"],
                "partner_new_alignment_site": ".",
                "number_of_stems":
                    row["number_of_stems"],
            }
        )


# ------------------------------------------------------------
# 4. Project pairing partners onto new alignment
# ------------------------------------------------------------

for row in projected:

    partner = row[
        "partner_sequence_position"
    ]

    if partner in (
        "",
        ".",
        "NA",
        "None",
        None,
    ):
        continue

    try:
        partner = int(partner)

    except ValueError:
        continue


    key = (
        row["dataset"],
        row["header"],
        partner
    )

    row["partner_new_alignment_site"] = (
        position_to_column.get(
            key,
            "."
        )
    )


# ------------------------------------------------------------
# 5. Write expanded per-sequence map
# ------------------------------------------------------------

FIELDS = [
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


with open(
    OUT_MAP,
    "w",
    newline=""
) as out:

    writer = csv.DictWriter(
        out,
        fieldnames=FIELDS,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(projected)


# ------------------------------------------------------------
# 6. Structural consensus for each alignment column
# ------------------------------------------------------------

by_site = defaultdict(list)

for row in projected:
    by_site[
        row["new_alignment_site"]
    ].append(row)


def consensus_region(rows):

    if not rows:
        return ".", 0.0, ""

    counts = Counter(
        row["structural_region"]
        for row in rows
    )

    region, n = counts.most_common(1)[0]

    distribution = ";".join(
        f"{region}:{count}"
        for region, count in sorted(
            counts.items(),
            key=lambda x: (-x[1], x[0])
        )
    )

    return (
        region,
        n / len(rows),
        distribution
    )


with open(
    OUT_CONS,
    "w",
    newline=""
) as out:

    writer = csv.writer(
        out,
        delimiter="\t"
    )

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

        rows = by_site.get(
            site,
            []
        )

        leu = [
            row for row in rows
            if row["dataset"] == "Leu"
        ]

        ser = [
            row for row in rows
            if row["dataset"] == "Ser"
        ]


        all_reg, all_sup, all_dist = (
            consensus_region(rows)
        )

        leu_reg, leu_sup, _ = (
            consensus_region(leu)
        )

        ser_reg, ser_sup, _ = (
            consensus_region(ser)
        )


        if rows:

            coordinates = Counter(
                row["structural_coordinate"]
                for row in rows
            )

            coordinate, ncoord = (
                coordinates.most_common(1)[0]
            )

            coord_support = (
                ncoord / len(rows)
            )

        else:

            coordinate = "."
            coord_support = 0.0


        writer.writerow(
            [
                site,
                len(leu),
                len(ser),
                len(rows),
                all_reg,
                f"{all_sup:.6f}",
                all_dist,
                leu_reg,
                f"{leu_sup:.6f}",
                ser_reg,
                f"{ser_sup:.6f}",
                coordinate,
                f"{coord_support:.6f}",
            ]
        )


# ------------------------------------------------------------
# 7. Validation
# ------------------------------------------------------------

unprojected_map_entries = (
    set(structural) -
    projected_keys
)


with open(OUT_VAL, "w") as out:

    out.write(
        "Expanded structural projection validation\n"
    )

    out.write(
        "=========================================\n\n"
    )

    out.write(
        f"Alignment length: {L}\n"
    )

    out.write(
        f"Alignment sequences: {len(records)}\n"
    )

    out.write(
        f"Modern Leu+Ser sequences: "
        f"{modern_sequences}\n"
    )

    out.write(
        f"Leu structural headers: "
        f"{len(headers['Leu'])}\n"
    )

    out.write(
        f"Ser structural headers: "
        f"{len(headers['Ser'])}\n"
    )

    out.write(
        f"Structural map entries: "
        f"{total_map_entries}\n"
    )

    out.write(
        f"Projected residues: "
        f"{len(projected)}\n\n"
    )

    out.write(
        f"Unmatched headers: "
        f"{len(unmatched_headers)}\n"
    )

    for item in unmatched_headers:
        out.write(
            "\t".join(map(str, item))
            + "\n"
        )


    out.write(
        f"\nMissing sequence positions: "
        f"{len(missing_positions)}\n"
    )

    for item in missing_positions[:100]:
        out.write(
            "\t".join(map(str, item))
            + "\n"
        )


    out.write(
        f"\nBase mismatches: "
        f"{len(base_mismatches)}\n"
    )

    for item in base_mismatches[:100]:
        out.write(
            "\t".join(map(str, item))
            + "\n"
        )


    out.write(
        f"\nMap entries not projected: "
        f"{len(unprojected_map_entries)}\n"
    )

    for item in sorted(
        unprojected_map_entries
    )[:100]:

        out.write(
            "\t".join(map(str, item))
            + "\n"
        )


print()
print("Alignment length:", L)
print("Alignment sequences:", len(records))
print("Modern sequences:", modern_sequences)
print("Projected residues:", len(projected))
print("Unmatched headers:", len(unmatched_headers))
print("Missing positions:", len(missing_positions))
print("Base mismatches:", len(base_mismatches))
print(
    "Map entries not projected:",
    len(unprojected_map_entries)
)
print()
print("Per-sequence map:", OUT_MAP)
print("Consensus:", OUT_CONS)
print("Validation:", OUT_VAL)
