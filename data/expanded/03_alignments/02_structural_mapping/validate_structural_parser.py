#!/usr/bin/env python3

import re
import csv
from pathlib import Path
from collections import defaultdict

OLDROOT = Path(
    "PROJECT_ROOT/archaea_trna_RefSeq_annotations_v4/"
    "results/analysis_01_validation/pipeline_phylogeny_asr"
)

SS_FILES = {
    "Leu": OLDROOT / "07_structural_mapping/Leu_modern.ss",
    "Ser": OLDROOT / "07_structural_mapping/Ser_modern.ss",
}

MAP_FILES = {
    "Leu": OLDROOT / "08_structural_interpretation/Leu_per_sequence_structural_map.tsv",
    "Ser": OLDROOT / "08_structural_interpretation/Ser_per_sequence_structural_map.tsv",
}


def parse_ss(path, dataset):
    records = []

    header = None
    anticodon = None
    anti_start = None
    anti_end = None
    seq = None
    struct = None

    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")

            m = re.match(r"^(.*)\.trna\d+\s+\(", line)

            if m:
                if header is not None and seq and struct:
                    records.append({
                        "dataset": dataset,
                        "header": header,
                        "anticodon": anticodon,
                        "anti_start": anti_start,
                        "anti_end": anti_end,
                        "seq": seq,
                        "struct": struct,
                    })

                header = m.group(1)
                anticodon = None
                anti_start = None
                anti_end = None
                seq = None
                struct = None
                continue

            m = re.search(
                r"Type:\s+\S+\s+Anticodon:\s+(\S+)\s+at\s+(\d+)-(\d+)",
                line
            )

            if m:
                anticodon = m.group(1)
                anti_start = int(m.group(2))
                anti_end = int(m.group(3))
                continue

            if line.startswith("Seq:"):
                seq = line.split("Seq:", 1)[1].strip().upper()
                continue

            if line.startswith("Str:"):
                struct = line.split("Str:", 1)[1].strip()
                continue

    if header is not None and seq and struct:
        records.append({
            "dataset": dataset,
            "header": header,
            "anticodon": anticodon,
            "anti_start": anti_start,
            "anti_end": anti_end,
            "seq": seq,
            "struct": struct,
        })

    return records


def contiguous_runs(values):
    values = sorted(values)

    if not values:
        return []

    runs = []
    start = prev = values[0]

    for x in values[1:]:
        if x == prev + 1:
            prev = x
        else:
            runs.append((start, prev))
            start = prev = x

    runs.append((start, prev))

    return runs


def parse_pairs(struct):
    stack = []
    pairs = {}

    for pos, char in enumerate(struct, start=1):

        if char == ">":
            stack.append(pos)

        elif char == "<":
            if not stack:
                raise ValueError(
                    f"Unbalanced structure at position {pos}"
                )

            left = stack.pop()

            pairs[left] = pos
            pairs[pos] = left

    if stack:
        raise ValueError("Unbalanced structure: unmatched >")

    return pairs


def build_map(record):

    seq = record["seq"]
    struct = record["struct"]
    anti_start = record["anti_start"]
    anti_end = record["anti_end"]

    if len(seq) != len(struct):
        raise ValueError(
            f"Length mismatch: {record['header']} "
            f"seq={len(seq)} struct={len(struct)}"
        )

    pairs = parse_pairs(struct)

    # Every contiguous run of ">" represents a 5' side of a stem.
    open_positions = [
        i for i, c in enumerate(struct, start=1)
        if c == ">"
    ]

    runs = contiguous_runs(open_positions)

    stems = []

    for start, end in runs:

        partners = [pairs[i] for i in range(start, end + 1)]

        stems.append({
            "open_start": start,
            "open_end": end,
            "close_start": min(partners),
            "close_end": max(partners),
        })

    if len(stems) < 4:
        raise ValueError(
            f"Too few stems ({len(stems)}): {record['header']}"
        )

    # Acceptor = outermost first stem.
    acceptor = stems[0]

    internal = stems[1:]

    # Anticodon stem is the internal stem enclosing
    # the known anticodon coordinates.
    anti_candidates = [
        s for s in internal
        if s["open_end"] < anti_start
        and s["close_start"] > anti_end
    ]

    if not anti_candidates:
        raise ValueError(
            f"Cannot identify anticodon stem: {record['header']}"
        )

    # Innermost stem enclosing anticodon.
    anti_stem = max(
        anti_candidates,
        key=lambda s: s["open_start"]
    )

    anti_index = internal.index(anti_stem)

    if anti_index < 1:
        raise ValueError(
            f"Cannot identify D stem: {record['header']}"
        )

    D_stem = internal[anti_index - 1]

    # Last internal stem = T stem.
    T_stem = internal[-1]

    # Any stem between anticodon and T is V-arm.
    variable_stems = internal[anti_index + 1:-1]

    annotations = {}

    number_of_stems = len(stems)

    def annotate_stem(stem, region):

        left = list(
            range(stem["open_start"], stem["open_end"] + 1)
        )

        right = list(
            range(stem["close_start"], stem["close_end"] + 1)
        )

        for i, pos in enumerate(left, start=1):
            annotations[pos] = {
                "region": region,
                "coordinate": f"{region}_5p_{i}",
                "paired": "yes",
                "partner": pairs[pos],
            }

        for i, pos in enumerate(right, start=1):
            annotations[pos] = {
                "region": region,
                "coordinate": f"{region}_3p_{i}",
                "paired": "yes",
                "partner": pairs[pos],
            }


    annotate_stem(acceptor, "acceptor_stem")
    annotate_stem(D_stem, "D_stem")
    annotate_stem(anti_stem, "anticodon_stem")
    annotate_stem(T_stem, "T_stem")

    if len(variable_stems) == 1:
        annotate_stem(variable_stems[0], "variable_stem")

    elif len(variable_stems) > 1:
        for n, stem in enumerate(variable_stems, start=1):
            annotate_stem(
                stem,
                f"variable_stem_{n}"
            )


    def annotate_unpaired(start, end, region, coordinate_start=1):

        if end < start:
            return

        n = coordinate_start

        for pos in range(start, end + 1):

            if pos in annotations:
                continue

            annotations[pos] = {
                "region": region,
                "coordinate": f"{region}_{n}",
                "paired": "no",
                "partner": ".",
            }

            n += 1


    # Acceptor -> D connector
    annotate_unpaired(
        acceptor["open_end"] + 1,
        D_stem["open_start"] - 1,
        "acceptor_D_connector"
    )

    # D loop
    annotate_unpaired(
        D_stem["open_end"] + 1,
        D_stem["close_start"] - 1,
        "D_loop"
    )

    # D -> anticodon connector
    annotate_unpaired(
        D_stem["close_end"] + 1,
        anti_stem["open_start"] - 1,
        "D_anticodon_connector"
    )

    # Anticodon loop
    loop_start = anti_stem["open_end"] + 1
    loop_end = anti_stem["close_start"] - 1

    loop_counter = 1

    for pos in range(loop_start, loop_end + 1):

        if anti_start <= pos <= anti_end:

            annotations[pos] = {
                "region": "anticodon",
                "coordinate": (
                    f"anticodon_{pos - anti_start + 1}"
                ),
                "paired": "no",
                "partner": ".",
            }

            # Canonical anticodon occupies loop positions 3-5.
            loop_counter += 1

        else:

            annotations[pos] = {
                "region": "anticodon_loop",
                "coordinate": f"anticodon_loop_{loop_counter}",
                "paired": "no",
                "partner": ".",
            }

            loop_counter += 1


    # Variable region:
    # segment between anticodon stem and T stem.
    v_start = anti_stem["close_end"] + 1
    v_end = T_stem["open_start"] - 1

    variable_region_counter = 1

    # First annotate variable-stem loops.
    for n, stem in enumerate(variable_stems, start=1):

        annotate_unpaired(
            stem["open_end"] + 1,
            stem["close_start"] - 1,
            "variable_loop"
        )

    # Everything else in the V-region is variable_region.
    for pos in range(v_start, v_end + 1):

        if pos in annotations:
            continue

        annotations[pos] = {
            "region": "variable_region",
            "coordinate": (
                f"variable_region_{variable_region_counter}"
            ),
            "paired": "no",
            "partner": ".",
        }

        variable_region_counter += 1


    # T loop
    annotate_unpaired(
        T_stem["open_end"] + 1,
        T_stem["close_start"] - 1,
        "T_loop"
    )

    # Anything between T-stem and acceptor 3' side.
    # Usually absent.
    annotate_unpaired(
        T_stem["close_end"] + 1,
        acceptor["close_start"] - 1,
        "T_acceptor_connector"
    )

    # Discriminator after acceptor stem.
    trailing = list(
        range(acceptor["close_end"] + 1, len(seq) + 1)
    )

    for i, pos in enumerate(trailing, start=1):

        coordinate = (
            "discriminator_73_candidate"
            if i == 1
            else f"trailing_base_{i}"
        )

        annotations[pos] = {
            "region": "discriminator_base",
            "coordinate": coordinate,
            "paired": "no",
            "partner": ".",
        }


    rows = []

    for pos in range(1, len(seq) + 1):

        if pos not in annotations:
            annotations[pos] = {
                "region": "unclassified",
                "coordinate": ".",
                "paired": (
                    "yes" if pos in pairs else "no"
                ),
                "partner": pairs.get(pos, "."),
            }

        a = annotations[pos]

        rows.append({
            "dataset": record["dataset"],
            "header": record["header"],
            "anticodon": record["anticodon"],
            "sequence_position": pos,
            "base": seq[pos - 1],
            "structural_region": a["region"],
            "structural_coordinate": a["coordinate"],
            "paired": a["paired"],
            "partner_sequence_position": a["partner"],
            "number_of_stems": number_of_stems,
        })

    return rows


def load_old_map(path):

    result = {}

    with open(path) as fh:

        reader = csv.DictReader(
            fh,
            delimiter="\t"
        )

        for row in reader:

            key = (
                row["header"],
                int(row["sequence_position"])
            )

            result[key] = row

    return result


fields_to_compare = [
    "base",
    "structural_region",
    "structural_coordinate",
    "paired",
    "partner_sequence_position",
    "number_of_stems",
]


for dataset in ("Leu", "Ser"):

    print()
    print("=" * 70)
    print(dataset)
    print("=" * 70)

    records = parse_ss(
        SS_FILES[dataset],
        dataset
    )

    reference = load_old_map(
        MAP_FILES[dataset]
    )

    predicted = {}

    for rec in records:

        for row in build_map(rec):

            key = (
                row["header"],
                row["sequence_position"]
            )

            predicted[key] = row

    print("SS records:", len(records))
    print("Reference positions:", len(reference))
    print("Predicted positions:", len(predicted))

    missing = set(reference) - set(predicted)
    extra = set(predicted) - set(reference)

    print("Missing positions:", len(missing))
    print("Extra positions:", len(extra))

    for field in fields_to_compare:

        compared = 0
        correct = 0
        mismatches = []

        for key in sorted(
            set(reference) & set(predicted)
        ):

            old = str(reference[key][field])
            new = str(predicted[key][field])

            compared += 1

            if old == new:
                correct += 1

            elif len(mismatches) < 10:
                mismatches.append(
                    (
                        key[0],
                        key[1],
                        old,
                        new
                    )
                )

        pct = (
            100.0 * correct / compared
            if compared else 0
        )

        print()
        print(
            f"{field}: "
            f"{correct}/{compared} "
            f"({pct:.3f}%)"
        )

        if mismatches:
            print("First mismatches:")

            for h, p, old, new in mismatches:
                print(
                    f"  pos={p}\t"
                    f"OLD={old}\tNEW={new}\t"
                    f"{h[:80]}"
                )
