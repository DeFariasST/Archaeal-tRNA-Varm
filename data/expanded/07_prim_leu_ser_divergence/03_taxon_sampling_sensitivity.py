#!/usr/bin/env python3

import csv
import itertools
from collections import defaultdict

INFILE = (
    "07_prim_leu_ser_divergence/"
    "species_family_prim_divergence.tsv"
)

ORIGINAL10 = {
    "Methanopyrus_kandleri",
    "Methanocaldococcus_jannaschii",
    "Methanococcus_aeolicus",
    "Methanosarcina_mazei",
    "Methanospirillum_hungatei",
    "Pyrobaculum_aerophilum",
    "Pyrococcus_abyssi",
    "Staphylothermus_marinus",
    "Sulfolobus_acidocaldarius",
    "Thermoplasma_acidophilum",
}

ADDED6 = {
    "Vulcanisaeta_moutnovskia",
    "Caldivirga_maquilingensis",
    "Pyrobaculum_islandicum",
    "Thermoproteus_tenax",
    "Saccharolobus_islandicus",
    "Ignisphaera_aggregans",
}

MODULES = [
    "acceptor_stem",
    "D_arm",
    "anticodon_arm",
    "V_arm",
    "T_arm",
    "discriminator_base",
]

METRICS = {
    "substitution":
        "mean_substitution_rate",
    "structural":
        "mean_structural_event_rate",
}


# ------------------------------------------------------------
# Read table
# ------------------------------------------------------------

data = defaultdict(dict)

with open(INFILE) as fh:

    r = csv.DictReader(fh, delimiter="\t")

    for row in r:

        species = row["species"]
        family = row["family"]
        module = row["module"]

        data[(species, module)][family] = row


all_species = sorted({
    species
    for species, module in data
})


print("Species in table:", len(all_species))
print()

missing_old = ORIGINAL10 - set(all_species)
missing_new = ADDED6 - set(all_species)

if missing_old:
    print("WARNING missing ORIGINAL10:", missing_old)

if missing_new:
    print("WARNING missing ADDED6:", missing_new)


# ------------------------------------------------------------
# Exact paired sign-flip permutation
# ------------------------------------------------------------

def permutation_p(diffs):

    n = len(diffs)

    if n == 0:
        return None

    obs = abs(sum(diffs) / n)

    total = 0
    extreme = 0

    for signs in itertools.product(
        (-1, 1),
        repeat=n
    ):

        stat = abs(
            sum(s*d for s, d in zip(signs, diffs))
            / n
        )

        total += 1

        if stat >= obs - 1e-12:
            extreme += 1

    return extreme / total


# ------------------------------------------------------------
# Analyze subset
# ------------------------------------------------------------

def analyze(label, species_set):

    species = sorted(
        set(all_species) & set(species_set)
    )

    print()
    print("=" * 80)
    print(label)
    print("N species =", len(species))
    print("=" * 80)

    for module in MODULES:

        print()
        print("###", module)

        for metric_name, column in METRICS.items():

            pairs = []

            for sp in species:

                key = (sp, module)

                if key not in data:
                    continue

                fam = data[key]

                if "Leu" not in fam or "Ser" not in fam:
                    continue

                lv = fam["Leu"][column]
                sv = fam["Ser"][column]

                if lv in {"NA", "", "."}:
                    continue

                if sv in {"NA", "", "."}:
                    continue

                leu = float(lv)
                ser = float(sv)

                pairs.append(
                    (sp, leu, ser, ser-leu)
                )

            if not pairs:
                print(metric_name, "NO DATA")
                continue

            leu_values = [x[1] for x in pairs]
            ser_values = [x[2] for x in pairs]
            diffs = [x[3] for x in pairs]

            mean_leu = sum(leu_values) / len(leu_values)
            mean_ser = sum(ser_values) / len(ser_values)
            delta = sum(diffs) / len(diffs)

            ser_gt = sum(x > 0 for x in diffs)
            leu_gt = sum(x < 0 for x in diffs)
            ties = sum(abs(x) < 1e-12 for x in diffs)

            p = permutation_p(diffs)

            print(
                f"{metric_name:12s} "
                f"n={len(pairs):2d} "
                f"Leu={mean_leu:.6f} "
                f"Ser={mean_ser:.6f} "
                f"delta={delta:+.6f} "
                f"[S>L {ser_gt}, L>S {leu_gt}, ties {ties}] "
                f"Pperm={p:.8g}"
            )


# ------------------------------------------------------------
# Run
# ------------------------------------------------------------

analyze(
    "ALL16",
    set(all_species)
)

analyze(
    "ORIGINAL10_ON_NEW_94SITE_PIPELINE",
    ORIGINAL10
)

analyze(
    "ADDED6_ONLY",
    ADDED6
)
