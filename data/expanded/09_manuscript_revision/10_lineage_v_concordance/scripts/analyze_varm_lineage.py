#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
import csv
import re
import numpy as np
from Bio import SeqIO


# ============================================================
# INPUT / OUTPUT
# ============================================================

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

OUTDIR.mkdir(parents=True, exist_ok=True)

# Alignment positions are 1-based in previous analyses.
# V-region = positions 48-69 inclusive.
V_SITES = set(range(48, 70))

N_PERM = 9999
SEED = 20261022


# ============================================================
# OPERATIONAL ARCHAEAL CLADES
# ============================================================

CLADE = {
    "Methanopyrus_kandleri": "Methanopyrales",

    "Methanocaldococcus_jannaschii": "Methanococcales",
    "Methanococcus_aeolicus": "Methanococcales",

    "Methanosarcina_mazei": "Methanosarcinales",

    "Methanospirillum_hungatei": "Methanomicrobiales",

    "Pyrococcus_abyssi": "Thermococcales",

    "Thermoplasma_acidophilum": "Thermoplasmatales",

    "Pyrobaculum_aerophilum": "Thermoproteales",
    "Pyrobaculum_islandicum": "Thermoproteales",
    "Caldivirga_maquilingensis": "Thermoproteales",
    "Thermoproteus_tenax": "Thermoproteales",
    "Vulcanisaeta_moutnovskia": "Thermoproteales",

    "Staphylothermus_marinus": "Desulfurococcales",
    "Ignisphaera_aggregans": "Desulfurococcales",

    "Sulfolobus_acidocaldarius": "Sulfolobales",
    "Saccharolobus_islandicus": "Sulfolobales",
}


# ============================================================
# HEADER PARSER
# Handles both old long headers and newer short headers
# ============================================================

def parse_header(header):

    parts = header.split("|")

    species = parts[0]

    family = None
    family_index = None

    for i, p in enumerate(parts):
        if p in {"Leu", "Ser"}:
            family = p
            family_index = i
            break

    if family is None:
        return None

    anticodon = None

    for p in parts:
        if p.startswith("anticodon="):
            anticodon = p.split("=", 1)[1]
            break

    if anticodon is None and family_index is not None:
        if family_index + 1 < len(parts):
            candidate = parts[family_index + 1]

            if re.fullmatch(r"[ACGTU]{3}", candidate, re.I):
                anticodon = candidate

    if anticodon is None:
        anticodon = "UNKNOWN"

    anticodon = anticodon.upper().replace("U", "T")

    return {
        "header": header,
        "species": species,
        "family": family,
        "anticodon": anticodon,
        "clade": CLADE.get(species, "UNASSIGNED"),
    }


# ============================================================
# LOAD DATA
# ============================================================

records = []

for rec in SeqIO.parse(ALIGNMENT, "fasta"):

    meta = parse_header(rec.description)

    if meta is None:
        # excludes Prim references
        continue

    seq = str(rec.seq).upper().replace("U", "T")

    if len(seq) != 94:
        raise RuntimeError(
            f"Unexpected alignment length for {rec.description}: "
            f"{len(seq)}"
        )

    meta["seq"] = seq
    records.append(meta)


print("=" * 70)
print("DATASET")
print("=" * 70)
print("Modern tRNAs:", len(records))
print("Leu:", sum(r["family"] == "Leu" for r in records))
print("Ser:", sum(r["family"] == "Ser" for r in records))
print("Species:", len(set(r["species"] for r in records)))
print("Clades:", len(set(r["clade"] for r in records)))


unknown = sorted(
    set(
        r["species"]
        for r in records
        if r["clade"] == "UNASSIGNED"
    )
)

if unknown:
    print("\nWARNING: unassigned species:")
    for x in unknown:
        print(" ", x)


# ============================================================
# WRITE METADATA
# ============================================================

with open(OUTDIR / "sequence_metadata.tsv", "w") as out:

    w = csv.writer(out, delimiter="\t")

    w.writerow([
        "header",
        "family",
        "species",
        "clade",
        "anticodon",
    ])

    for r in records:
        w.writerow([
            r["header"],
            r["family"],
            r["species"],
            r["clade"],
            r["anticodon"],
        ])


# ============================================================
# DISTANCE
# gap/base difference counts as difference.
# gap/gap is ignored.
# ============================================================

def p_distance(seq1, seq2, sites):

    diff = 0
    comparable = 0

    for site in sites:

        a = seq1[site - 1]
        b = seq2[site - 1]

        if a == "-" and b == "-":
            continue

        comparable += 1

        if a != b:
            diff += 1

    if comparable == 0:
        return np.nan

    return diff / comparable


ALL_SITES = set(range(1, 95))
CORE_SITES = ALL_SITES - V_SITES


def distance_matrix(rows, sites):

    n = len(rows)

    D = np.zeros((n, n), dtype=float)

    for i in range(n):
        for j in range(i + 1, n):

            d = p_distance(
                rows[i]["seq"],
                rows[j]["seq"],
                sites
            )

            D[i, j] = d
            D[j, i] = d

    return D


# ============================================================
# PERMANOVA
# ============================================================

def gower_matrix(D):

    n = D.shape[0]

    J = (
        np.eye(n)
        - np.ones((n, n)) / n
    )

    return -0.5 * J @ (D ** 2) @ J


def factor_ss(G, labels):

    labels = np.asarray(labels)

    groups = sorted(set(labels))

    n = len(labels)
    k = len(groups)

    X = np.zeros((n, k))

    for j, g in enumerate(groups):
        X[:, j] = (labels == g).astype(float)

    H = X @ np.linalg.pinv(X)

    ss_factor = np.trace(H @ G)
    ss_total = np.trace(G)

    df_factor = k - 1
    df_resid = n - k

    ss_resid = ss_total - ss_factor

    if df_factor <= 0 or df_resid <= 0:
        return np.nan, np.nan, np.nan

    F = (
        (ss_factor / df_factor)
        /
        (ss_resid / df_resid)
    )

    R2 = ss_factor / ss_total

    return F, R2, ss_factor


def permanova(D, labels, nperm=N_PERM, seed=SEED):

    labels = np.asarray(labels)

    G = gower_matrix(D)

    Fobs, R2, _ = factor_ss(G, labels)

    rng = np.random.default_rng(seed)

    ge = 0

    for _ in range(nperm):

        perm = rng.permutation(labels)

        Fperm, _, _ = factor_ss(G, perm)

        if np.isfinite(Fperm) and Fperm >= Fobs:
            ge += 1

    p = (ge + 1) / (nperm + 1)

    return Fobs, R2, p


# ============================================================
# MANTEL
# ============================================================

def upper_triangle(D):

    idx = np.triu_indices_from(D, k=1)

    return D[idx]


def pearson(x, y):

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    if np.std(x) == 0 or np.std(y) == 0:
        return np.nan

    return np.corrcoef(x, y)[0, 1]


def mantel(D1, D2, nperm=N_PERM, seed=SEED):

    obs = pearson(
        upper_triangle(D1),
        upper_triangle(D2)
    )

    rng = np.random.default_rng(seed)

    ge = 0

    n = D1.shape[0]

    for _ in range(nperm):

        perm = rng.permutation(n)

        D2p = D2[np.ix_(perm, perm)]

        rp = pearson(
            upper_triangle(D1),
            upper_triangle(D2p)
        )

        if abs(rp) >= abs(obs):
            ge += 1

    p = (ge + 1) / (nperm + 1)

    return obs, p


# ============================================================
# WITHIN/BETWEEN GROUP DISTANCES
# ============================================================

def within_between(D, labels):

    within = []
    between = []

    n = len(labels)

    for i in range(n):
        for j in range(i + 1, n):

            if labels[i] == labels[j]:
                within.append(D[i, j])
            else:
                between.append(D[i, j])

    return (
        np.mean(within) if within else np.nan,
        np.mean(between) if between else np.nan,
        len(within),
        len(between),
    )


# ============================================================
# ANALYSIS
# ============================================================

permanova_rows = []
mantel_rows = []
within_between_rows = []


for family in ["Leu", "Ser"]:

    subset = [
        r for r in records
        if r["family"] == family
    ]

    print()
    print("=" * 70)
    print(family)
    print("=" * 70)

    print("N:", len(subset))
    print(
        "Anticodons:",
        sorted(set(r["anticodon"] for r in subset))
    )

    D_v = distance_matrix(
        subset,
        V_SITES
    )

    D_core = distance_matrix(
        subset,
        CORE_SITES
    )

    D_full = distance_matrix(
        subset,
        ALL_SITES
    )

    # --------------------------------------------------------
    # PERMANOVA for V arm, core and full tRNA
    # --------------------------------------------------------

    for region, D in [
        ("V_arm", D_v),
        ("core_without_V", D_core),
        ("full_tRNA", D_full),
    ]:

        for factor in [
            "clade",
            "species",
            "anticodon",
        ]:

            labels = [
                r[factor]
                for r in subset
            ]

            F, R2, p = permanova(
                D,
                labels
            )

            permanova_rows.append([
                family,
                region,
                factor,
                len(subset),
                len(set(labels)),
                F,
                R2,
                p,
            ])

            print(
                f"{region:15s} "
                f"{factor:10s} "
                f"R2={R2:.4f} "
                f"F={F:.4f} "
                f"P={p:.4g}"
            )

            w, b, nw, nb = within_between(
                D,
                labels
            )

            within_between_rows.append([
                family,
                region,
                factor,
                w,
                b,
                b - w,
                nw,
                nb,
            ])

    # --------------------------------------------------------
    # V-arm / core concordance
    # --------------------------------------------------------

    r_v_core, p_v_core = mantel(
        D_v,
        D_core
    )

    r_v_full, p_v_full = mantel(
        D_v,
        D_full
    )

    mantel_rows.append([
        family,
        "V_arm_vs_core_without_V",
        r_v_core,
        p_v_core,
    ])

    mantel_rows.append([
        family,
        "V_arm_vs_full_tRNA",
        r_v_full,
        p_v_full,
    ])

    print()
    print(
        "Mantel V-arm vs core:",
        f"r={r_v_core:.4f}",
        f"P={p_v_core:.4g}"
    )

    print(
        "Mantel V-arm vs full:",
        f"r={r_v_full:.4f}",
        f"P={p_v_full:.4g}"
    )

    # --------------------------------------------------------
    # Pairwise table
    # --------------------------------------------------------

    pairfile = OUTDIR / f"{family}_pairwise_distances.tsv"

    with open(pairfile, "w") as out:

        w = csv.writer(out, delimiter="\t")

        w.writerow([
            "seq1",
            "seq2",
            "species1",
            "species2",
            "clade1",
            "clade2",
            "anticodon1",
            "anticodon2",
            "same_species",
            "same_clade",
            "same_anticodon",
            "V_arm_distance",
            "core_without_V_distance",
            "full_tRNA_distance",
        ])

        n = len(subset)

        for i in range(n):
            for j in range(i + 1, n):

                a = subset[i]
                b = subset[j]

                w.writerow([
                    a["header"],
                    b["header"],
                    a["species"],
                    b["species"],
                    a["clade"],
                    b["clade"],
                    a["anticodon"],
                    b["anticodon"],
                    int(a["species"] == b["species"]),
                    int(a["clade"] == b["clade"]),
                    int(a["anticodon"] == b["anticodon"]),
                    D_v[i, j],
                    D_core[i, j],
                    D_full[i, j],
                ])


# ============================================================
# WRITE OUTPUT TABLES
# ============================================================

with open(OUTDIR / "permanova_results.tsv", "w") as out:

    w = csv.writer(out, delimiter="\t")

    w.writerow([
        "family",
        "region",
        "factor",
        "n_sequences",
        "n_groups",
        "pseudo_F",
        "R2",
        "permutation_p",
    ])

    w.writerows(permanova_rows)


with open(OUTDIR / "mantel_results.tsv", "w") as out:

    w = csv.writer(out, delimiter="\t")

    w.writerow([
        "family",
        "comparison",
        "mantel_r",
        "permutation_p",
    ])

    w.writerows(mantel_rows)


with open(OUTDIR / "within_between_distances.tsv", "w") as out:

    w = csv.writer(out, delimiter="\t")

    w.writerow([
        "family",
        "region",
        "factor",
        "mean_within",
        "mean_between",
        "between_minus_within",
        "n_within_pairs",
        "n_between_pairs",
    ])

    w.writerows(within_between_rows)


# ============================================================
# SHORT REPORT
# ============================================================

report = OUTDIR / "summary.txt"

with open(report, "w") as out:

    out.write(
        "V-arm lineage signal and whole-tRNA concordance\n"
    )
    out.write("=" * 60 + "\n\n")

    out.write(
        "Dataset: expanded 94-site Leu/Ser alignment\n"
    )
    out.write(
        f"Modern sequences: {len(records)}\n"
    )
    out.write(
        "V-region: alignment positions 48-69\n\n"
    )

    out.write("PERMANOVA\n")
    out.write("-" * 60 + "\n")

    for row in permanova_rows:

        (
            family,
            region,
            factor,
            n,
            ng,
            F,
            R2,
            p,
        ) = row

        out.write(
            f"{family}\t{region}\t{factor}\t"
            f"R2={R2:.4f}\t"
            f"F={F:.4f}\t"
            f"P={p:.6g}\n"
        )

    out.write("\nMantel concordance\n")
    out.write("-" * 60 + "\n")

    for family, comparison, r, p in mantel_rows:

        out.write(
            f"{family}\t{comparison}\t"
            f"r={r:.4f}\t"
            f"P={p:.6g}\n"
        )


print()
print("=" * 70)
print("DONE")
print("=" * 70)

print("Results:")
print(OUTDIR)

