#!/usr/bin/env python3

from Bio import Phylo
from pathlib import Path
import re

FILES = {
    "94": Path(
        "04_phylogeny/main_94sites/"
        "Leu_Ser_Prim_expanded_94sites.treefile"
    ),
    "92": Path(
        "04_phylogeny/sensitivity_92sites/"
        "Leu_Ser_Prim_expanded_92sites.treefile"
    ),
}

ALRT_CUTOFF = 80.0
UFBOOT_CUTOFF = 95.0


def classify(name):
    if name.startswith("Prim_tRNA_"):
        return "Prim"
    if "|Leu|" in name:
        return "Leu"
    if "|Ser|" in name:
        return "Ser"
    return "Other"


def support_from_label(label):
    if not label:
        return None

    parts = str(label).split("/")

    if len(parts) < 3:
        return None

    try:
        alrt = float(parts[-2])
        ufboot = float(parts[-1])
        return alrt, ufboot
    except ValueError:
        return None


def canonical_split(side, all_tips):

    side = frozenset(side)
    other = frozenset(all_tips - side)

    if len(side) <= 1 or len(other) <= 1:
        return None

    if len(side) < len(other):
        return side

    if len(other) < len(side):
        return other

    return min(
        side,
        other,
        key=lambda x: tuple(sorted(x))
    )


def get_splits(tree):

    all_tips = {
        t.name for t in tree.get_terminals()
    }

    splits = {}

    for clade in tree.find_clades(order="preorder"):

        if clade == tree.root:
            continue

        side = {
            t.name for t in clade.get_terminals()
        }

        key = canonical_split(
            side,
            all_tips
        )

        if key is None:
            continue

        support = support_from_label(
            clade.name
        )

        # Same unrooted edge should only occur once after
        # canonicalization. If duplicated, retain support.
        if key not in splits or (
            support is not None
            and splits[key] is None
        ):
            splits[key] = support

    return all_tips, splits


def strong(support):
    return (
        support is not None
        and support[0] >= ALRT_CUTOFF
        and support[1] >= UFBOOT_CUTOFF
    )


def composition(split):
    counts = {
        "Leu": 0,
        "Ser": 0,
        "Prim": 0,
        "Other": 0,
    }

    for name in split:
        counts[classify(name)] += 1

    return (
        f"n={len(split)} "
        f"Leu={counts['Leu']} "
        f"Ser={counts['Ser']} "
        f"Prim={counts['Prim']}"
    )


trees = {
    k: Phylo.read(v, "newick")
    for k, v in FILES.items()
}

tips94, s94 = get_splits(trees["94"])
tips92, s92 = get_splits(trees["92"])

assert tips94 == tips92

alltips = tips94

strong94 = {
    s for s, sup in s94.items()
    if strong(sup)
}

strong92 = {
    s for s, sup in s92.items()
    if strong(sup)
}

print("Support thresholds:")
print("SH-aLRT >=", ALRT_CUTOFF)
print("UFBoot  >=", UFBOOT_CUTOFF)

print()
print("94-site splits:", len(s94))
print("92-site splits:", len(s92))

print()
print("Strong 94-site splits:", len(strong94))
print("Strong 92-site splits:", len(strong92))

print()
print(
    "Strong in both:",
    len(strong94 & strong92)
)

print(
    "94 strong splits present in 92 topology:",
    len(strong94 & set(s92))
)

print(
    "92 strong splits present in 94 topology:",
    len(strong92 & set(s94))
)

print(
    "Strong 94 splits absent from 92:",
    len(strong94 - set(s92))
)

print(
    "Strong 92 splits absent from 94:",
    len(strong92 - set(s94))
)


# Prim split
prim = frozenset(
    x for x in alltips
    if classify(x) == "Prim"
)

prim_split = canonical_split(
    prim,
    alltips
)

print()
print("=== PRIM SPLIT ===")

for label, data in [
    ("94", s94),
    ("92", s92),
]:
    print(
        label,
        data.get(prim_split)
    )


# Strong disagreements
print()
print("=== STRONG SPLITS UNIQUE TO 94 ===")

for split in sorted(
    strong94 - set(s92),
    key=lambda x: (len(x), sorted(x))
)[:20]:

    print(
        composition(split),
        "support=",
        s94[split]
    )


print()
print("=== STRONG SPLITS UNIQUE TO 92 ===")

for split in sorted(
    strong92 - set(s94),
    key=lambda x: (len(x), sorted(x))
)[:20]:

    print(
        composition(split),
        "support=",
        s92[split]
    )


# Shared topology but support changes
shared = set(s94) & set(s92)

changes = []

for split in shared:

    a = s94[split]
    b = s92[split]

    if a is None or b is None:
        continue

    delta = max(
        abs(a[0] - b[0]),
        abs(a[1] - b[1])
    )

    changes.append(
        (delta, split, a, b)
    )

print()
print("=== LARGEST SUPPORT CHANGES ON SHARED SPLITS ===")

for delta, split, a, b in sorted(
    changes,
    reverse=True,
    key=lambda x: x[0]
)[:15]:

    print(
        composition(split),
        "94=", a,
        "92=", b,
        "delta=", round(delta, 2)
    )
