#!/usr/bin/env python3

import csv
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
import statistics

STATE = Path(
    "08_fixed_backbone_sensitivity/"
    "Leu_Ser_Prim_expanded_fixed97_PrimEdge_ASR.state"
)

ALIGNMENT = Path(
    "08_fixed_backbone_sensitivity/"
    "Archaea_tRNA_Leu_Ser_Prim_expanded_fixed97.fasta"
)

STRUCT = Path(
    "../original/03_structural_mapping/"
    "Leu_Ser_combined_alignment_structural_consensus.tsv"
)

GAPS = Path(
    "08_fixed_backbone_sensitivity/"
    "column_gap_profile_fixed97.tsv"
)

OUTDIR = Path("08_fixed_backbone_sensitivity/prim_relative")
OUTDIR.mkdir(exist_ok=True)

POST_THRESHOLD = 0.80
PRIM_PRESENT = 0.75
PRIM_ABSENT = 0.25


# ------------------------------------------------------------
# Structural modules
# ------------------------------------------------------------

REGION_TO_MODULE = {

    "acceptor_stem":
        "acceptor_stem",

    "D_stem":
        "D_arm",
    "D_loop":
        "D_arm",

    "anticodon_stem":
        "anticodon_arm",
    "anticodon_loop":
        "anticodon_arm",
    "anticodon":
        "anticodon_arm",

    "variable_stem":
        "V_arm",
    "variable_loop":
        "V_arm",
    "variable_region":
        "V_arm",

    "T_stem":
        "T_arm",
    "T_loop":
        "T_arm",

    "discriminator_base":
        "discriminator_base",
}

MODULE_ORDER = [
    "acceptor_stem",
    "D_arm",
    "anticodon_arm",
    "V_arm",
    "T_arm",
    "discriminator_base",
]


# ------------------------------------------------------------
# Load PRIM_MRCA ASR
# ------------------------------------------------------------

prim = {}

with open(STATE) as fh:

    reader = csv.DictReader(
        (
            line for line in fh
            if line.strip()
            and not line.startswith("#")
        ),
        delimiter="\t"
    )

    for row in reader:

        if row["Node"] != "PRIM_MRCA":
            continue

        site = int(row["Site"])

        probs = {
            "A": float(row["p_A"]),
            "C": float(row["p_C"]),
            "G": float(row["p_G"]),
            "T": float(row["p_T"]),
        }

        prim[site] = {
            "state": row["State"].upper().replace("U", "T"),
            "posterior": max(probs.values()),
        }


if len(prim) != 97:
    raise SystemExit(
        f"ERROR: PRIM_MRCA has {len(prim)} sites; expected 97"
    )


# ------------------------------------------------------------
# Load Prim occupancy
# ------------------------------------------------------------

prim_occ = {}

with open(GAPS) as fh:

    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:

        site = int(row["column"])

        prim_occ[site] = (
            1.0 - float(row["Prim_gap_fraction"])
        )


# ------------------------------------------------------------
# Load structural annotation
# ------------------------------------------------------------

site_info = {}

with open(STRUCT) as fh:

    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:

        site = int(row["alignment_site"])
        region = row["consensus_region"]

        module = REGION_TO_MODULE.get(region)

        site_info[site] = {
            "region": region,
            "module": module,
            "coordinate": row["consensus_coordinate"],
            "region_support":
                float(row["region_support_fraction"]),
        }


# ------------------------------------------------------------
# Classify Prim structural status
# ------------------------------------------------------------

def prim_structural_status(occ):

    if occ >= PRIM_PRESENT:
        return "present"

    if occ <= PRIM_ABSENT:
        return "absent"

    return "ambiguous"


# ------------------------------------------------------------
# Write site definition table
# ------------------------------------------------------------

site_table = OUTDIR / "prim_reference_sites.tsv"

with open(site_table, "w") as out:

    out.write(
        "site\tregion\tmodule\tcoordinate\t"
        "Prim_state\tPrim_posterior\tPrim_occupancy\t"
        "Prim_structural_status\t"
        "substitution_eligible\n"
    )

    for site in range(1, 98):

        info = site_info.get(
            site,
            {
                "region": ".",
                "module": None,
                "coordinate": ".",
                "region_support": 0.0,
            }
        )

        occ = prim_occ[site]
        status = prim_structural_status(occ)

        eligible = (
            info["module"] is not None
            and status == "present"
            and prim[site]["posterior"] >= POST_THRESHOLD
        )

        out.write(
            f"{site}\t"
            f"{info['region']}\t"
            f"{info['module'] or '.'}\t"
            f"{info['coordinate']}\t"
            f"{prim[site]['state']}\t"
            f"{prim[site]['posterior']:.6f}\t"
            f"{occ:.3f}\t"
            f"{status}\t"
            f"{int(eligible)}\n"
        )


# ------------------------------------------------------------
# Read modern Leu and Ser sequences
# ------------------------------------------------------------

records = []

for record in SeqIO.parse(ALIGNMENT, "fasta"):

    header = record.description

    if "|Leu|" in header:
        family = "Leu"
    elif "|Ser|" in header:
        family = "Ser"
    else:
        continue

    species = header.split("|")[0]

    seq = str(record.seq).upper().replace("U", "T")

    if len(seq) != 97:
        raise SystemExit(
            f"ERROR: {record.id} length={len(seq)}, expected 97"
        )

    records.append(
        {
            "id": record.id,
            "header": header,
            "species": species,
            "family": family,
            "seq": seq,
        }
    )


print(f"Modern sequences loaded: {len(records)}")
print(
    "Leu:",
    sum(x["family"] == "Leu" for x in records)
)
print(
    "Ser:",
    sum(x["family"] == "Ser" for x in records)
)


# ------------------------------------------------------------
# Calculate sequence-level divergence
# ------------------------------------------------------------

seq_rows = []

for rec in records:

    seq = rec["seq"]

    for module in MODULE_ORDER:

        sub_comparable = 0
        substitutions = 0

        struct_evaluable = 0
        gains = 0
        losses = 0

        prim_present_sites = 0
        prim_absent_sites = 0

        modern_present_on_prim_present = 0

        for site in range(1, 98):

            info = site_info.get(site)

            if (
                info is None
                or info["module"] != module
            ):
                continue

            base = seq[site - 1]
            modern_present = base not in {"-", "."}

            occ = prim_occ[site]
            status = prim_structural_status(occ)

            # ----------------------------------------
            # Structural gain/loss
            # ----------------------------------------

            if status == "present":

                struct_evaluable += 1
                prim_present_sites += 1

                if modern_present:
                    modern_present_on_prim_present += 1
                else:
                    losses += 1

            elif status == "absent":

                struct_evaluable += 1
                prim_absent_sites += 1

                if modern_present:
                    gains += 1

            # ----------------------------------------
            # Nucleotide substitution
            # ----------------------------------------

            if (
                status == "present"
                and prim[site]["posterior"] >= POST_THRESHOLD
                and modern_present
            ):

                sub_comparable += 1

                if base != prim[site]["state"]:
                    substitutions += 1


        sub_rate = (
            substitutions / sub_comparable
            if sub_comparable
            else None
        )

        gain_rate = (
            gains / prim_absent_sites
            if prim_absent_sites
            else None
        )

        loss_rate = (
            losses / prim_present_sites
            if prim_present_sites
            else None
        )

        structural_event_rate = (
            (gains + losses) / struct_evaluable
            if struct_evaluable
            else None
        )

        seq_rows.append(
            {
                "species": rec["species"],
                "family": rec["family"],
                "sequence_id": rec["id"],
                "module": module,

                "sub_comparable": sub_comparable,
                "substitutions": substitutions,
                "substitution_rate": sub_rate,

                "prim_present_sites": prim_present_sites,
                "prim_absent_sites": prim_absent_sites,
                "struct_evaluable": struct_evaluable,

                "gains": gains,
                "losses": losses,
                "gain_rate": gain_rate,
                "loss_rate": loss_rate,
                "structural_event_rate":
                    structural_event_rate,
            }
        )


# ------------------------------------------------------------
# Write sequence-level table
# ------------------------------------------------------------

seq_out = OUTDIR / "sequence_prim_divergence.tsv"

fields = [
    "species",
    "family",
    "sequence_id",
    "module",
    "sub_comparable",
    "substitutions",
    "substitution_rate",
    "prim_present_sites",
    "prim_absent_sites",
    "struct_evaluable",
    "gains",
    "losses",
    "gain_rate",
    "loss_rate",
    "structural_event_rate",
]

with open(seq_out, "w") as out:

    writer = csv.DictWriter(
        out,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in seq_rows:

        printable = row.copy()

        for key in [
            "substitution_rate",
            "gain_rate",
            "loss_rate",
            "structural_event_rate",
        ]:
            if printable[key] is not None:
                printable[key] = f"{printable[key]:.6f}"
            else:
                printable[key] = "NA"

        writer.writerow(printable)


# ------------------------------------------------------------
# Aggregate isoacceptors within species
#
# Each species therefore contributes ONE value for Leu
# and ONE value for Ser.
# ------------------------------------------------------------

grouped = defaultdict(list)

for row in seq_rows:

    grouped[
        (
            row["species"],
            row["family"],
            row["module"]
        )
    ].append(row)


species_rows = []

for (species, family, module), rows in sorted(grouped.items()):

    def mean_valid(field):
        values = [
            x[field]
            for x in rows
            if x[field] is not None
        ]

        if not values:
            return None

        return statistics.mean(values)

    species_rows.append(
        {
            "species": species,
            "family": family,
            "module": module,
            "n_isoacceptors": len(rows),

            "mean_substitution_rate":
                mean_valid("substitution_rate"),

            "mean_gain_rate":
                mean_valid("gain_rate"),

            "mean_loss_rate":
                mean_valid("loss_rate"),

            "mean_structural_event_rate":
                mean_valid("structural_event_rate"),
        }
    )


species_out = (
    OUTDIR /
    "species_family_prim_divergence.tsv"
)

species_fields = [
    "species",
    "family",
    "module",
    "n_isoacceptors",
    "mean_substitution_rate",
    "mean_gain_rate",
    "mean_loss_rate",
    "mean_structural_event_rate",
]

with open(species_out, "w") as out:

    writer = csv.DictWriter(
        out,
        fieldnames=species_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in species_rows:

        printable = row.copy()

        for key in [
            "mean_substitution_rate",
            "mean_gain_rate",
            "mean_loss_rate",
            "mean_structural_event_rate",
        ]:

            if printable[key] is not None:
                printable[key] = f"{printable[key]:.6f}"
            else:
                printable[key] = "NA"

        writer.writerow(printable)


# ------------------------------------------------------------
# Descriptive module summary across species
# ------------------------------------------------------------

summary_out = (
    OUTDIR /
    "module_prim_divergence_summary.tsv"
)

with open(summary_out, "w") as out:

    out.write(
        "module\tfamily\tn_species\t"
        "mean_substitution_rate\t"
        "median_substitution_rate\t"
        "mean_structural_event_rate\t"
        "median_structural_event_rate\n"
    )

    for module in MODULE_ORDER:

        for family in ["Leu", "Ser"]:

            subset = [
                x for x in species_rows
                if x["module"] == module
                and x["family"] == family
            ]

            subs = [
                x["mean_substitution_rate"]
                for x in subset
                if x["mean_substitution_rate"] is not None
            ]

            structs = [
                x["mean_structural_event_rate"]
                for x in subset
                if x["mean_structural_event_rate"] is not None
            ]

            mean_sub = (
                statistics.mean(subs)
                if subs else None
            )

            median_sub = (
                statistics.median(subs)
                if subs else None
            )

            mean_struct = (
                statistics.mean(structs)
                if structs else None
            )

            median_struct = (
                statistics.median(structs)
                if structs else None
            )

            def fmt(x):
                return (
                    f"{x:.6f}"
                    if x is not None
                    else "NA"
                )

            out.write(
                f"{module}\t"
                f"{family}\t"
                f"{len(subset)}\t"
                f"{fmt(mean_sub)}\t"
                f"{fmt(median_sub)}\t"
                f"{fmt(mean_struct)}\t"
                f"{fmt(median_struct)}\n"
            )


# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

print()
print("=== PRIM-LIKE RELATIVE DIVERGENCE ===")
print()

print("Posterior threshold:", POST_THRESHOLD)
print("Prim present threshold:", PRIM_PRESENT)
print("Prim absent threshold:", PRIM_ABSENT)

print()
print("=== MODULE SITE COUNTS ===")
print()

for module in MODULE_ORDER:

    sites = [
        site
        for site in range(1, 98)
        if site_info.get(site, {}).get("module") == module
    ]

    present = sum(
        prim_structural_status(prim_occ[s]) == "present"
        for s in sites
    )

    absent = sum(
        prim_structural_status(prim_occ[s]) == "absent"
        for s in sites
    )

    ambiguous = sum(
        prim_structural_status(prim_occ[s]) == "ambiguous"
        for s in sites
    )

    reliable_sub = sum(
        prim_structural_status(prim_occ[s]) == "present"
        and prim[s]["posterior"] >= POST_THRESHOLD
        for s in sites
    )

    print(
        f"{module:20s} "
        f"sites={len(sites):2d} "
        f"Prim_present={present:2d} "
        f"Prim_absent={absent:2d} "
        f"ambiguous={ambiguous:2d} "
        f"substitution_sites={reliable_sub:2d}"
    )

print()
print("=== MEAN DIVERGENCE ACROSS SPECIES ===")
print()

for module in MODULE_ORDER:

    print(module)

    for family in ["Leu", "Ser"]:

        subset = [
            x for x in species_rows
            if x["module"] == module
            and x["family"] == family
        ]

        subs = [
            x["mean_substitution_rate"]
            for x in subset
            if x["mean_substitution_rate"] is not None
        ]

        structs = [
            x["mean_structural_event_rate"]
            for x in subset
            if x["mean_structural_event_rate"] is not None
        ]

        ms = statistics.mean(subs) if subs else None
        mt = statistics.mean(structs) if structs else None

        print(
            f"  {family:3s} "
            f"substitution="
            f"{ms:.4f}" if ms is not None
            else f"  {family:3s} substitution=NA",
            end=""
        )

        if mt is not None:
            print(
                f" structural={mt:.4f}"
            )
        else:
            print(
                " structural=NA"
            )

    print()


print("Files written:")
print(" ", site_table)
print(" ", seq_out)
print(" ", species_out)
print(" ", summary_out)
