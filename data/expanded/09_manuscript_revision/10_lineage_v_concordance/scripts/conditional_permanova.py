#!/usr/bin/env python3

from pathlib import Path
import csv
import numpy as np
from Bio import SeqIO

ROOT = Path.home() / "bioinfo" / "Varmnew_expanded"

ALIGNMENT = (
    ROOT /
    "03_alignments/01_qinsi/"
    "Archaea_tRNA_Leu_Ser_Prim_expanded_QINSI.fasta"
)

OUTDIR = (
    ROOT /
    "09_manuscript_revision/"
    "10_lineage_v_concordance/results"
)

META = OUTDIR / "sequence_metadata.tsv"

N_PERM = 9999
SEED = 20261022

V_SITES = set(range(48,70))
ALL_SITES = set(range(1,95))
CORE_SITES = ALL_SITES - V_SITES


# ------------------------------------------------------------
# Read metadata
# ------------------------------------------------------------

metadata = {}

with open(META) as fh:
    r = csv.DictReader(fh, delimiter="\t")
    for row in r:
        metadata[row["header"]] = row


records = []

for rec in SeqIO.parse(ALIGNMENT, "fasta"):

    if rec.description not in metadata:
        continue

    m = metadata[rec.description].copy()

    m["seq"] = str(rec.seq).upper().replace("U","T")

    records.append(m)


# ------------------------------------------------------------
# Distances
# ------------------------------------------------------------

def pdistance(a,b,sites):

    d = 0
    n = 0

    for site in sites:

        x = a[site-1]
        y = b[site-1]

        if x == "-" and y == "-":
            continue

        n += 1

        if x != y:
            d += 1

    return d/n if n else np.nan


def distance_matrix(rows, sites):

    n = len(rows)

    D = np.zeros((n,n))

    for i in range(n):
        for j in range(i+1,n):

            d = pdistance(
                rows[i]["seq"],
                rows[j]["seq"],
                sites
            )

            D[i,j] = d
            D[j,i] = d

    return D


# ------------------------------------------------------------
# Gower centered matrix
# ------------------------------------------------------------

def gower(D):

    n = len(D)

    J = np.eye(n) - np.ones((n,n))/n

    return -0.5 * J @ (D**2) @ J


# ------------------------------------------------------------
# Design matrix
# ------------------------------------------------------------

def factor_matrix(labels):

    levels = sorted(set(labels))

    # treatment coding: omit first level
    if len(levels) <= 1:
        return np.empty((len(labels),0))

    cols = []

    for level in levels[1:]:

        cols.append(
            np.array(
                [1.0 if x == level else 0.0 for x in labels]
            )
        )

    return np.column_stack(cols)


def design(rows, factors):

    X = [np.ones(len(rows))]

    for factor in factors:

        M = factor_matrix(
            [r[factor] for r in rows]
        )

        if M.shape[1]:
            X.append(M)

    return np.column_stack(X)


def hat(X):

    return X @ np.linalg.pinv(X)


# ------------------------------------------------------------
# Conditional term test
# ------------------------------------------------------------

def conditional_test(G, rows, reduced, full, nperm=N_PERM):

    X0 = design(rows, reduced)
    X1 = design(rows, full)

    H0 = hat(X0)
    H1 = hat(X1)

    n = len(rows)

    rank0 = np.linalg.matrix_rank(X0)
    rank1 = np.linalg.matrix_rank(X1)

    df_term = rank1 - rank0
    df_resid = n - rank1

    if df_term <= 0 or df_resid <= 0:
        return np.nan, np.nan, np.nan

    ss_term = np.trace((H1-H0) @ G)
    ss_resid = np.trace((np.eye(n)-H1) @ G)

    pseudoF = (
        (ss_term/df_term) /
        (ss_resid/df_resid)
    )

    ss_total = np.trace(G)

    partial_R2 = ss_term / ss_total

    rng = np.random.default_rng(SEED)

    ge = 0

    for _ in range(nperm):

        perm = rng.permutation(n)

        Gp = G[np.ix_(perm,perm)]

        ss_t = np.trace((H1-H0) @ Gp)
        ss_r = np.trace((np.eye(n)-H1) @ Gp)

        if ss_r <= 0:
            continue

        Fp = (
            (ss_t/df_term) /
            (ss_r/df_resid)
        )

        if Fp >= pseudoF:
            ge += 1

    p = (ge+1)/(nperm+1)

    return pseudoF, partial_R2, p


# ------------------------------------------------------------
# Run
# ------------------------------------------------------------

rows_out = []

regions = {
    "V_arm": V_SITES,
    "core_without_V": CORE_SITES,
    "full_tRNA": ALL_SITES,
}

for family in ["Leu","Ser"]:

    subset = [
        r for r in records
        if r["family"] == family
    ]

    print()
    print("="*70)
    print(family)
    print("="*70)

    for region,sites in regions.items():

        D = distance_matrix(
            subset,
            sites
        )

        G = gower(D)

        tests = [
            (
                "clade_given_anticodon",
                ["anticodon"],
                ["anticodon","clade"]
            ),
            (
                "anticodon_given_clade",
                ["clade"],
                ["clade","anticodon"]
            ),
            (
                "species_given_anticodon",
                ["anticodon"],
                ["anticodon","species"]
            ),
            (
                "anticodon_given_species",
                ["species"],
                ["species","anticodon"]
            ),
        ]

        for name,reduced,full in tests:

            F,R2,p = conditional_test(
                G,
                subset,
                reduced,
                full
            )

            rows_out.append([
                family,
                region,
                name,
                F,
                R2,
                p
            ])

            print(
                f"{region:15s} "
                f"{name:27s} "
                f"partial_R2={R2:.4f} "
                f"F={F:.4f} "
                f"P={p:.4g}"
            )


with open(
    OUTDIR/"conditional_permanova.tsv",
    "w"
) as out:

    w = csv.writer(out,delimiter="\t")

    w.writerow([
        "family",
        "region",
        "test",
        "pseudo_F",
        "partial_R2",
        "permutation_p"
    ])

    w.writerows(rows_out)

