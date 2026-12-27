#!/usr/bin/env python3

import csv
from collections import Counter, defaultdict
from pathlib import Path

OLD = Path(
    "~/bioinfo/archaea_trna_RefSeq_annotations_v4/"
    "results/analysis_01_validation/"
    "pipeline_phylogeny_asr_Leu_Ser_Prim/"
    "23_prim_leu_ser_divergence"
).expanduser()

NEW = Path("07_prim_leu_ser_divergence")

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


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


oldref = [
    x for x in read_tsv(OLD / "prim_reference_sites.tsv")
    if x["module"] == "V_arm"
]

newref = [
    x for x in read_tsv(NEW / "prim_reference_sites.tsv")
    if x["module"] == "V_arm"
]


def summarize(label, rows):

    print()
    print("=" * 78)
    print(label)
    print("=" * 78)

    print("Total V-arm columns:", len(rows))

    status = Counter(
        x["Prim_structural_status"]
        for x in rows
    )

    print("Prim structural status:", dict(status))

    eligible = sum(
        int(x["substitution_eligible"])
        for x in rows
    )

    print("Substitution-eligible:", eligible)

    print()
    print(
        "site\tcoordinate\tstate\tpost\toccupancy\t"
        "status\teligible"
    )

    for x in rows:
        print(
            f"{x['site']}\t"
            f"{x['coordinate']}\t"
            f"{x['Prim_state']}\t"
            f"{x['Prim_posterior']}\t"
            f"{x['Prim_occupancy']}\t"
            f"{x['Prim_structural_status']}\t"
            f"{x['substitution_eligible']}"
        )


summarize("OLD 97-SITE V-ARM", oldref)
summarize("NEW 94-SITE V-ARM", newref)


# ------------------------------------------------------------
# Compare structural coordinates
# ------------------------------------------------------------

def by_coord(rows):

    d = defaultdict(list)

    for x in rows:
        d[x["coordinate"]].append(x)

    return d


o = by_coord(oldref)
n = by_coord(newref)

coords = sorted(set(o) | set(n))

print()
print("=" * 78)
print("COORDINATE COMPARISON")
print("=" * 78)

print(
    "coordinate\t"
    "old_site\told_state\told_occ\told_status\told_eligible\t"
    "new_site\tnew_state\tnew_occ\tnew_status\tnew_eligible"
)

for c in coords:

    oo = o.get(c, [])
    nn = n.get(c, [])

    old = oo[0] if len(oo) == 1 else None
    new = nn[0] if len(nn) == 1 else None

    print(
        f"{c}\t"
        f"{old['site'] if old else '.'}\t"
        f"{old['Prim_state'] if old else '.'}\t"
        f"{old['Prim_occupancy'] if old else '.'}\t"
        f"{old['Prim_structural_status'] if old else '.'}\t"
        f"{old['substitution_eligible'] if old else '.'}\t"
        f"{new['site'] if new else '.'}\t"
        f"{new['Prim_state'] if new else '.'}\t"
        f"{new['Prim_occupancy'] if new else '.'}\t"
        f"{new['Prim_structural_status'] if new else '.'}\t"
        f"{new['substitution_eligible'] if new else '.'}"
    )


# ------------------------------------------------------------
# Compare actual denominators in ORIGINAL10
# ------------------------------------------------------------

oldseq = [
    x for x in read_tsv(OLD / "sequence_prim_divergence.tsv")
    if x["module"] == "V_arm"
    and x["species"] in ORIGINAL10
]

newseq = [
    x for x in read_tsv(NEW / "sequence_prim_divergence.tsv")
    if x["module"] == "V_arm"
    and x["species"] in ORIGINAL10
]


def denom_summary(label, rows):

    print()
    print("=" * 78)
    print(label)
    print("=" * 78)

    for fam in ("Leu", "Ser"):

        rr = [x for x in rows if x["family"] == fam]

        print()
        print(fam, "sequences:", len(rr))

        for field in [
            "sub_comparable",
            "prim_present_sites",
            "prim_absent_sites",
            "struct_evaluable",
        ]:

            vals = [int(x[field]) for x in rr]

            print(
                field,
                "min=", min(vals),
                "max=", max(vals),
                "mean=", round(sum(vals)/len(vals), 3),
                "unique=", sorted(set(vals))
            )


denom_summary(
    "OLD ORIGINAL10 V-ARM DENOMINATORS",
    oldseq
)

denom_summary(
    "NEW ORIGINAL10 V-ARM DENOMINATORS",
    newseq
)
