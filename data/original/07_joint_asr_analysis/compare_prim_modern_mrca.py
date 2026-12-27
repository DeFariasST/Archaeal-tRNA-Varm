#!/usr/bin/env python3

import csv
from collections import Counter, defaultdict

STATE = "06_prim_rooted_asr/Leu_Ser_Prim_97sites_Prim_rooted_ASR.state"
STRUCT = "03_structural_mapping/Leu_Ser_combined_alignment_structural_consensus.tsv"
GAPS = "02_alignment_validation/column_gap_profile.tsv"

OUT = "07_joint_asr_analysis/Prim_vs_Modern_MRCA_sites.tsv"
SUMMARY = "07_joint_asr_analysis/Prim_vs_Modern_MRCA_summary.txt"
REGIONS = "07_joint_asr_analysis/Prim_vs_Modern_MRCA_by_region.tsv"

NMODERN = 82

# Conservative thresholds
OCC_THRESHOLD = 0.75
POST_THRESHOLD = 0.80
INDEL_DIFF = 0.50


# ----------------------------------------------------------
# Load ASR state file
# ----------------------------------------------------------

states = defaultdict(dict)

with open(STATE) as fh:
    reader = csv.DictReader(
        (line for line in fh if line.strip() and not line.startswith("#")),
        delimiter="\t"
    )

    for row in reader:

        node = row["Node"]

        if node not in {"PRIM_MRCA", "MODERN_MRCA"}:
            continue

        site = int(row["Site"])

        probs = {
            "A": float(row["p_A"]),
            "C": float(row["p_C"]),
            "G": float(row["p_G"]),
            "T": float(row["p_T"]),
        }

        states[node][site] = {
            "state": row["State"],
            "posterior": max(probs.values())
        }


for node in ("PRIM_MRCA", "MODERN_MRCA"):
    if len(states[node]) != 97:
        raise SystemExit(
            f"ERROR: {node} has {len(states[node])} sites, expected 97"
        )


# ----------------------------------------------------------
# Structural annotation
# ----------------------------------------------------------

struct = {}

with open(STRUCT) as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:
        site = int(row["alignment_site"])

        struct[site] = {
            "region": row["consensus_region"],
            "coordinate": row["consensus_coordinate"],
            "modern_annotated": int(row["all_annotated"]),
        }


# ----------------------------------------------------------
# Gap profile
# ----------------------------------------------------------

gap = {}

with open(GAPS) as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:
        site = int(row["column"])

        gap[site] = {
            "Leu_gap": float(row["Leu_gap_fraction"]),
            "Ser_gap": float(row["Ser_gap_fraction"]),
            "Prim_gap": float(row["Prim_gap_fraction"]),
        }


# ----------------------------------------------------------
# Compare nodes
# ----------------------------------------------------------

rows = []

raw_prim = []
raw_modern = []

masked_prim = []
masked_modern = []

for site in range(1, 98):

    p = states["PRIM_MRCA"][site]
    m = states["MODERN_MRCA"][site]

    region = struct.get(site, {}).get("region", ".")
    coordinate = struct.get(site, {}).get("coordinate", ".")

    modern_annotated = struct.get(site, {}).get("modern_annotated", 0)

    modern_occ = modern_annotated / NMODERN
    prim_occ = 1.0 - gap[site]["Prim_gap"]

    raw_prim.append(p["state"])
    raw_modern.append(m["state"])

    prim_reliable = (
        prim_occ >= OCC_THRESHOLD and
        p["posterior"] >= POST_THRESHOLD
    )

    modern_reliable = (
        modern_occ >= OCC_THRESHOLD and
        m["posterior"] >= POST_THRESHOLD
    )

    masked_prim.append(p["state"] if prim_reliable else "N")
    masked_modern.append(m["state"] if modern_reliable else "N")

    substitution_comparable = prim_reliable and modern_reliable

    if substitution_comparable:
        if p["state"] == m["state"]:
            comparison = "same"
        else:
            comparison = "substitution"
    else:
        comparison = "not_substitution_comparable"

    occ_diff = modern_occ - prim_occ

    if abs(occ_diff) >= INDEL_DIFF:
        if occ_diff > 0:
            indel_pattern = "modern_presence_enriched"
        else:
            indel_pattern = "prim_presence_enriched"
    else:
        indel_pattern = "no_strong_presence_difference"

    rows.append({
        "site": site,
        "region": region,
        "coordinate": coordinate,

        "Prim_state": p["state"],
        "Prim_posterior": p["posterior"],
        "Prim_occupancy": prim_occ,

        "Modern_state": m["state"],
        "Modern_posterior": m["posterior"],
        "Modern_occupancy": modern_occ,

        "comparison": comparison,
        "indel_pattern": indel_pattern,

        "Leu_gap_fraction": gap[site]["Leu_gap"],
        "Ser_gap_fraction": gap[site]["Ser_gap"],
        "Prim_gap_fraction": gap[site]["Prim_gap"],
    })


# ----------------------------------------------------------
# Write site table
# ----------------------------------------------------------

fields = list(rows[0].keys())

with open(OUT, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
    writer.writeheader()

    for r in rows:
        x = dict(r)

        for k in (
            "Prim_posterior",
            "Prim_occupancy",
            "Modern_posterior",
            "Modern_occupancy",
            "Leu_gap_fraction",
            "Ser_gap_fraction",
            "Prim_gap_fraction",
        ):
            x[k] = f"{x[k]:.6f}"

        writer.writerow(x)


# ----------------------------------------------------------
# Regional summary
# ----------------------------------------------------------

regional = defaultdict(lambda: Counter())

for r in rows:
    reg = r["region"]

    regional[reg]["sites"] += 1

    if r["comparison"] == "same":
        regional[reg]["comparable_same"] += 1

    elif r["comparison"] == "substitution":
        regional[reg]["high_conf_substitution"] += 1

    if r["indel_pattern"] != "no_strong_presence_difference":
        regional[reg]["strong_presence_difference"] += 1


with open(REGIONS, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "structural_region",
        "alignment_sites",
        "high_conf_same",
        "high_conf_substitutions",
        "strong_presence_differences"
    ])

    for reg in sorted(regional):
        c = regional[reg]

        writer.writerow([
            reg,
            c["sites"],
            c["comparable_same"],
            c["high_conf_substitution"],
            c["strong_presence_difference"],
        ])


# ----------------------------------------------------------
# Global summary
# ----------------------------------------------------------

comparable = [
    r for r in rows
    if r["comparison"] in {"same", "substitution"}
]

subs = [
    r for r in rows
    if r["comparison"] == "substitution"
]

indels = [
    r for r in rows
    if r["indel_pattern"] != "no_strong_presence_difference"
]


with open(SUMMARY, "w") as out:

    out.write("Prim MRCA vs Modern MRCA\n")
    out.write("========================\n\n")

    out.write(
        f"Occupancy threshold for substitution comparison: "
        f"{OCC_THRESHOLD:.2f}\n"
    )

    out.write(
        f"Posterior threshold: {POST_THRESHOLD:.2f}\n"
    )

    out.write(
        f"Presence/absence difference threshold: "
        f"{INDEL_DIFF:.2f}\n\n"
    )

    out.write(f"Alignment sites: {len(rows)}\n")
    out.write(
        f"High-confidence substitution-comparable sites: "
        f"{len(comparable)}\n"
    )

    out.write(
        f"High-confidence identical states: "
        f"{sum(r['comparison']=='same' for r in comparable)}\n"
    )

    out.write(
        f"High-confidence substitutions: {len(subs)}\n"
    )

    out.write(
        f"Strong presence/absence differences: {len(indels)}\n\n"
    )

    out.write("High-confidence substitutions\n")
    out.write("-----------------------------\n")

    for r in subs:
        out.write(
            f"site={r['site']}\t"
            f"{r['region']}\t"
            f"{r['coordinate']}\t"
            f"{r['Prim_state']}>{r['Modern_state']}\t"
            f"pPrim={r['Prim_posterior']:.3f}\t"
            f"pModern={r['Modern_posterior']:.3f}\n"
        )

    out.write("\nStrong presence/absence differences\n")
    out.write("-----------------------------------\n")

    for r in indels:
        out.write(
            f"site={r['site']}\t"
            f"{r['region']}\t"
            f"{r['indel_pattern']}\t"
            f"PrimOcc={r['Prim_occupancy']:.3f}\t"
            f"ModernOcc={r['Modern_occupancy']:.3f}\t"
            f"LeuGap={r['Leu_gap_fraction']:.3f}\t"
            f"SerGap={r['Ser_gap_fraction']:.3f}\n"
        )

    out.write("\nRaw ASR sequences\n")
    out.write("-----------------\n")
    out.write("PRIM_MRCA   " + "".join(raw_prim) + "\n")
    out.write("MODERN_MRCA " + "".join(raw_modern) + "\n")

    out.write("\nOccupancy/posterior masked sequences\n")
    out.write("------------------------------------\n")
    out.write("PRIM_MRCA   " + "".join(masked_prim) + "\n")
    out.write("MODERN_MRCA " + "".join(masked_modern) + "\n")


print("Analysis completed.")
print("Sites:", len(rows))
print("Comparable substitution sites:", len(comparable))
print("High-confidence substitutions:", len(subs))
print("Strong presence/absence differences:", len(indels))
