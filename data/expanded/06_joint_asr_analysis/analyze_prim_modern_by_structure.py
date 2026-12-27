#!/usr/bin/env python3

import csv
from collections import defaultdict

SITES = (
    "05_prim_rooted_asr/"
    "Prim_vs_Modern_MRCA_sites.tsv"
)

STRUCT = (
    "03_alignments/02_structural_mapping/"
    "Leu_Ser_expanded_alignment_structural_consensus.tsv"
)

OUT_SITES = (
    "06_joint_asr_analysis/"
    "Prim_vs_Modern_MRCA_structural.tsv"
)

OUT_REGIONS = (
    "06_joint_asr_analysis/"
    "Prim_vs_Modern_MRCA_by_region.tsv"
)

OUT_MODULES = (
    "06_joint_asr_analysis/"
    "Prim_vs_Modern_MRCA_by_module.tsv"
)

# --------------------------------------------------
# Structural annotation
# --------------------------------------------------

struct = {}

with open(STRUCT) as fh:
    r = csv.DictReader(fh, delimiter="\t")

    for row in r:
        site = int(row["alignment_site"])

        struct[site] = {
            "region": row["consensus_region"],
            "region_support":
                float(row["region_support_fraction"]),
            "coordinate":
                row["consensus_coordinate"],
        }


# --------------------------------------------------
# Broad structural modules
# --------------------------------------------------

def module(region):

    if region == "acceptor_stem":
        return "acceptor_stem"

    if region == "discriminator_base":
        return "discriminator"

    if region in {
        "D_stem",
        "D_loop",
    }:
        return "D_arm"

    if region in {
        "acceptor_D_connector",
        "D_anticodon_connector",
    }:
        return "connectors"

    if region in {
        "anticodon_stem",
        "anticodon_loop",
        "anticodon",
    }:
        return "anticodon_arm"

    if region in {
        "variable_region",
        "variable_stem",
        "variable_loop",
    }:
        return "V_region"

    if region in {
        "T_stem",
        "T_loop",
    }:
        return "T_arm"

    return region


# --------------------------------------------------
# Read ASR comparison
# --------------------------------------------------

rows = []

with open(SITES) as fh:
    r = csv.DictReader(fh, delimiter="\t")

    for row in r:

        site = int(row["site"])

        pp = float(row["Prim_posterior"])
        mp = float(row["Modern_posterior"])

        changed = int(row["changed"])

        high_conf = (
            changed == 1
            and pp >= 0.80
            and mp >= 0.80
        )

        s = struct[site]

        rows.append({
            "site": site,
            "Prim_state": row["Prim_state"],
            "Prim_posterior": pp,
            "Modern_state": row["Modern_state"],
            "Modern_posterior": mp,
            "changed": changed,
            "high_confidence_change":
                int(high_conf),
            "structural_region":
                s["region"],
            "structural_coordinate":
                s["coordinate"],
            "structural_support":
                s["region_support"],
            "module":
                module(s["region"]),
        })


# --------------------------------------------------
# Site-level output
# --------------------------------------------------

fields = list(rows[0].keys())

with open(OUT_SITES, "w", newline="") as out:

    w = csv.DictWriter(
        out,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(rows)


# --------------------------------------------------
# Region summary
# --------------------------------------------------

def summarize(key):

    groups = defaultdict(list)

    for row in rows:
        groups[row[key]].append(row)

    result = []

    for name, rr in groups.items():

        n = len(rr)
        changed = sum(x["changed"] for x in rr)
        hc = sum(
            x["high_confidence_change"]
            for x in rr
        )

        result.append({
            key: name,
            "sites": n,
            "changed_sites": changed,
            "fraction_changed":
                changed / n,
            "high_confidence_changes": hc,
            "fraction_high_confidence_changed":
                hc / n,
        })

    return sorted(
        result,
        key=lambda x:
            (-x["fraction_high_confidence_changed"],
             x[key])
    )


for key, outfile in [
    ("structural_region", OUT_REGIONS),
    ("module", OUT_MODULES),
]:

    summary = summarize(key)

    with open(outfile, "w", newline="") as out:

        fields = list(summary[0].keys())

        w = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t"
        )

        w.writeheader()
        w.writerows(summary)


# --------------------------------------------------
# Console summary
# --------------------------------------------------

changed = [
    x for x in rows
    if x["changed"]
]

hc = [
    x for x in rows
    if x["high_confidence_change"]
]

print("Total alignment sites:", len(rows))
print("Changed sites:", len(changed))
print(
    "High-confidence changed sites:",
    len(hc)
)

print()
print("HIGH-CONFIDENCE CHANGES")

for x in hc:

    print(
        f"{x['site']:>2} "
        f"{x['Prim_state']}→{x['Modern_state']} "
        f"{x['structural_region']} "
        f"{x['structural_coordinate']} "
        f"struct_support={x['structural_support']:.3f}"
    )

print()
print("LOW-CONFIDENCE CHANGED SITES")

for x in changed:

    if not x["high_confidence_change"]:

        print(
            f"{x['site']} "
            f"{x['Prim_state']}→{x['Modern_state']} "
            f"PrimP={x['Prim_posterior']:.3f} "
            f"ModernP={x['Modern_posterior']:.3f} "
            f"{x['structural_region']}"
        )
