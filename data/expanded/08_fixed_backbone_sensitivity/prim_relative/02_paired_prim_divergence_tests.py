#!/usr/bin/env python3

import csv
import itertools
import math
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

INPUT = Path(
    "08_fixed_backbone_sensitivity/prim_relative/"
    "species_family_prim_divergence.tsv"
)

OUT = Path(
    "08_fixed_backbone_sensitivity/prim_relative/"
    "paired_prim_divergence_tests.tsv"
)

REPORT = Path(
    "08_fixed_backbone_sensitivity/prim_relative/"
    "paired_prim_divergence_report.txt"
)

MODULES = [
    "acceptor_stem",
    "D_arm",
    "anticodon_arm",
    "V_arm",
    "T_arm",
    "discriminator_base",
]

METRICS = [
    (
        "substitution",
        "mean_substitution_rate"
    ),
    (
        "structural",
        "mean_structural_event_rate"
    ),
]


# ---------------------------------------------------------
# Load data
# ---------------------------------------------------------

data = defaultdict(dict)

with open(INPUT) as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:
        key = (
            row["species"],
            row["module"]
        )
        data[key][row["family"]] = row


# ---------------------------------------------------------
# Helpers
# ---------------------------------------------------------

def parse_value(x):
    if x in {"NA", "", None}:
        return None
    return float(x)


def exact_sign_flip_test(diffs):
    """
    Exact paired permutation test.

    Under H0, Leu and Ser labels are exchangeable
    within each species, equivalent to independently
    flipping the sign of every paired difference.

    Statistic:
        absolute mean paired difference

    Two-sided exact P:
        proportion of all 2^n sign assignments with
        |mean| >= |observed mean|.
    """

    diffs = np.asarray(diffs, dtype=float)

    if len(diffs) == 0:
        return None

    if np.allclose(diffs, 0.0):
        return None

    observed = abs(np.mean(diffs))

    extreme = 0
    total = 0

    for signs in itertools.product(
        (-1.0, 1.0),
        repeat=len(diffs)
    ):
        perm = diffs * np.asarray(signs)

        stat = abs(np.mean(perm))

        if stat >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def bh_fdr(pvalues):
    """
    Benjamini-Hochberg FDR.
    Input: list of (index, p).
    Returns dictionary index -> q.
    """

    ranked = sorted(
        pvalues,
        key=lambda x: x[1]
    )

    m = len(ranked)

    raw_q = []

    for rank, (idx, p) in enumerate(
        ranked,
        start=1
    ):
        q = p * m / rank
        raw_q.append([idx, q])

    # Enforce monotonicity from largest rank backward
    min_q = 1.0
    adjusted = {}

    for idx, q in reversed(raw_q):
        min_q = min(min_q, q, 1.0)
        adjusted[idx] = min_q

    return adjusted


# ---------------------------------------------------------
# Run paired tests
# ---------------------------------------------------------

results = []

for module in MODULES:

    for metric_name, field in METRICS:

        pairs = []

        for species, mod in sorted(data):

            if mod != module:
                continue

            fam = data[(species, mod)]

            if (
                "Leu" not in fam
                or "Ser" not in fam
            ):
                continue

            L = parse_value(
                fam["Leu"][field]
            )

            S = parse_value(
                fam["Ser"][field]
            )

            if L is None or S is None:
                continue

            pairs.append(
                (species, L, S, S - L)
            )

        diffs = [
            x[3]
            for x in pairs
        ]

        n = len(diffs)

        positive = sum(
            d > 1e-12
            for d in diffs
        )

        negative = sum(
            d < -1e-12
            for d in diffs
        )

        ties = n - positive - negative

        informative = positive + negative

        mean_L = statistics.mean(
            x[1] for x in pairs
        )

        mean_S = statistics.mean(
            x[2] for x in pairs
        )

        mean_diff = statistics.mean(diffs)
        median_diff = statistics.median(diffs)

        perm_p = exact_sign_flip_test(diffs)

        # Exact two-sided sign test
        if informative > 0:
            sign_p = binomtest(
                positive,
                n=informative,
                p=0.5,
                alternative="two-sided"
            ).pvalue
        else:
            sign_p = None

        if mean_diff > 1e-12:
            direction = "Ser>Leu"
        elif mean_diff < -1e-12:
            direction = "Leu>Ser"
        else:
            direction = "equal"

        results.append({
            "module": module,
            "metric": metric_name,
            "n_species": n,
            "informative_species": informative,
            "Ser_gt_Leu": positive,
            "Leu_gt_Ser": negative,
            "ties": ties,
            "mean_Leu": mean_L,
            "mean_Ser": mean_S,
            "mean_difference_Ser_minus_Leu":
                mean_diff,
            "median_difference_Ser_minus_Leu":
                median_diff,
            "direction": direction,
            "permutation_p": perm_p,
            "sign_test_p": sign_p,
            "permutation_FDR": None,
        })


# ---------------------------------------------------------
# BH correction over informative permutation tests
# ---------------------------------------------------------

valid_p = [
    (i, r["permutation_p"])
    for i, r in enumerate(results)
    if r["permutation_p"] is not None
]

adjusted = bh_fdr(valid_p)

for i, q in adjusted.items():
    results[i]["permutation_FDR"] = q


# ---------------------------------------------------------
# Write TSV
# ---------------------------------------------------------

fields = [
    "module",
    "metric",
    "n_species",
    "informative_species",
    "Ser_gt_Leu",
    "Leu_gt_Ser",
    "ties",
    "mean_Leu",
    "mean_Ser",
    "mean_difference_Ser_minus_Leu",
    "median_difference_Ser_minus_Leu",
    "direction",
    "permutation_p",
    "permutation_FDR",
    "sign_test_p",
]

with open(OUT, "w") as out:

    writer = csv.DictWriter(
        out,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in results:

        p = row.copy()

        for key in [
            "mean_Leu",
            "mean_Ser",
            "mean_difference_Ser_minus_Leu",
            "median_difference_Ser_minus_Leu",
            "permutation_p",
            "permutation_FDR",
            "sign_test_p",
        ]:
            if p[key] is None:
                p[key] = "NA"
            else:
                p[key] = f"{p[key]:.8f}"

        writer.writerow(p)


# ---------------------------------------------------------
# Text report
# ---------------------------------------------------------

lines = []

lines.append(
    "=== PAIRED PRIM-LIKE DIVERGENCE TESTS ==="
)
lines.append("")

lines.append(
    "Difference definition: Ser - Leu"
)
lines.append(
    "Positive values = Ser is more divergent from Prim-like"
)
lines.append(
    "Negative values = Leu is more divergent from Prim-like"
)
lines.append("")

lines.append(
    "Primary test: exact paired sign-flip permutation"
)
lines.append(
    "Statistic: absolute mean paired difference"
)
lines.append(
    "Number of species: 16"
)
lines.append(
    "Maximum permutations per test: 2^16 = 65536"
)
lines.append(
    "Multiple-testing correction: Benjamini-Hochberg FDR"
)
lines.append("")

for module in MODULES:

    lines.append(
        f"=== {module} ==="
    )

    for r in results:

        if r["module"] != module:
            continue

        def fmt(x):
            if x is None:
                return "NA"
            return f"{x:.6g}"

        lines.append(
            f"{r['metric']:12s} "
            f"Leu={r['mean_Leu']:.4f} "
            f"Ser={r['mean_Ser']:.4f} "
            f"delta={r['mean_difference_Ser_minus_Leu']:+.4f} "
            f"[Ser>Leu {r['Ser_gt_Leu']}, "
            f"Leu>Ser {r['Leu_gt_Ser']}, "
            f"ties {r['ties']}] "
            f"Pperm={fmt(r['permutation_p'])} "
            f"FDR={fmt(r['permutation_FDR'])} "
            f"Psign={fmt(r['sign_test_p'])}"
        )

    lines.append("")


text = "\n".join(lines)

print(text)

with open(REPORT, "w") as out:
    out.write(text + "\n")


print("Files written:")
print(" ", OUT)
print(" ", REPORT)
