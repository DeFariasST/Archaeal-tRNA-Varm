#!/usr/bin/env python3

import csv
from pathlib import Path

from structural_parser_core import parse_ss, build_map


BASE = Path(
    "PROJECT_ROOT/Varmnew_expanded/"
    "03_alignments/02_structural_mapping"
)

DATASETS = {
    "Leu": BASE / "new_ss/Leu_new.ss",
    "Ser": BASE / "new_ss/Ser_new.ss",
}


FIELDS = [
    "dataset",
    "header",
    "anticodon",
    "sequence_position",
    "base",
    "structural_region",
    "structural_coordinate",
    "paired",
    "partner_sequence_position",
    "number_of_stems",
]


for dataset, ssfile in DATASETS.items():

    records = parse_ss(ssfile, dataset)

    all_rows = []

    for rec in records:
        rows = build_map(rec)
        all_rows.extend(rows)

    outfile = (
        BASE /
        f"{dataset}_new_per_sequence_structural_map.tsv"
    )

    with open(outfile, "w", newline="") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=FIELDS,
            delimiter="\t"
        )

        writer.writeheader()

        for row in all_rows:
            writer.writerow({
                field: row[field]
                for field in FIELDS
            })

    headers = {
        row["header"]
        for row in all_rows
    }

    unclassified = [
        row
        for row in all_rows
        if row["structural_region"] == "unclassified"
    ]

    print()
    print("=" * 60)
    print(dataset)
    print("=" * 60)
    print("SS records:", len(records))
    print("Mapped sequences:", len(headers))
    print("Mapped positions:", len(all_rows))
    print("Unclassified positions:", len(unclassified))
    print("Output:", outfile)

    if unclassified:
        print()
        print("WARNING: first unclassified positions")

        for row in unclassified[:20]:
            print(
                row["header"],
                row["sequence_position"],
                row["base"]
            )
