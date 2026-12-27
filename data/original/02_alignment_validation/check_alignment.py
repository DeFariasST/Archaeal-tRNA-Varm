from collections import Counter, defaultdict
from statistics import median

fasta = "01_alignment/Archaea_tRNA_Leu_Ser_Prim_QINSI.fasta"

seqs = []
header = None
buf = []

with open(fasta) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                seqs.append((header, "".join(buf).upper()))
            header = line[1:]
            buf = []
        else:
            buf.append(line)

if header is not None:
    seqs.append((header, "".join(buf).upper()))

def group(h):
    if "|Leu|" in h:
        return "Leu"
    if "|Ser|" in h:
        return "Ser"
    if h.startswith("Prim_"):
        return "Prim"
    return "Other"

lengths = {len(s) for _, s in seqs}

if len(lengths) != 1:
    raise SystemExit(f"ERROR: different aligned lengths: {lengths}")

L = lengths.pop()

groups = defaultdict(list)
for h, s in seqs:
    groups[group(h)].append((h, s))

# Sequence-level statistics
with open("02_alignment_validation/sequence_lengths.tsv", "w") as out:
    out.write("group\theader\taligned_length\tungapped_length\tgaps\tambiguous\n")

    for h, s in seqs:
        ungapped = s.replace("-", "")
        ambiguous = sum(
            1 for x in ungapped
            if x not in {"A","C","G","T","U"}
        )

        out.write(
            f"{group(h)}\t{h}\t{len(s)}\t{len(ungapped)}\t"
            f"{s.count('-')}\t{ambiguous}\n"
        )

# Column-level statistics
with open("02_alignment_validation/column_gap_profile.tsv", "w") as out:

    out.write(
        "column\t"
        "all_gap_fraction\t"
        "Leu_gap_fraction\t"
        "Ser_gap_fraction\t"
        "Prim_gap_fraction\t"
        "Leu_residues\t"
        "Ser_residues\t"
        "Prim_residues\n"
    )

    for i in range(L):

        vals = {}

        for g in ["Leu", "Ser", "Prim"]:
            chars = [s[i] for _, s in groups[g]]
            n = len(chars)
            gaps = chars.count("-")
            frac = gaps / n if n else 0
            residues = Counter(x for x in chars if x != "-")

            vals[g] = (
                frac,
                ",".join(f"{k}:{v}" for k,v in sorted(residues.items()))
            )

        allchars = [s[i] for _,s in seqs]
        allgap = allchars.count("-") / len(allchars)

        out.write(
            f"{i+1}\t"
            f"{allgap:.4f}\t"
            f"{vals['Leu'][0]:.4f}\t"
            f"{vals['Ser'][0]:.4f}\t"
            f"{vals['Prim'][0]:.4f}\t"
            f"{vals['Leu'][1]}\t"
            f"{vals['Ser'][1]}\t"
            f"{vals['Prim'][1]}\n"
        )

# Summary
with open("02_alignment_validation/alignment_summary.txt", "w") as out:

    out.write(f"Number of sequences: {len(seqs)}\n")
    out.write(f"Alignment length: {L}\n\n")

    for g in ["Leu","Ser","Prim"]:
        data = groups[g]
        ulens = [len(s.replace("-","")) for _,s in data]
        gaps = [s.count("-") for _,s in data]

        out.write(f"{g}\n")
        out.write(f"  n = {len(data)}\n")
        out.write(
            f"  ungapped length = "
            f"{min(ulens)}-{max(ulens)} "
            f"(median {median(ulens)})\n"
        )
        out.write(
            f"  gaps = {min(gaps)}-{max(gaps)} "
            f"(median {median(gaps)})\n\n"
        )

    anygap = 0
    halfgap = 0
    allgap = 0

    for i in range(L):
        chars = [s[i] for _,s in seqs]
        frac = chars.count("-") / len(chars)

        if frac > 0:
            anygap += 1
        if frac >= 0.5:
            halfgap += 1
        if frac == 1:
            allgap += 1

    out.write(f"Columns containing >=1 gap: {anygap}\n")
    out.write(f"Columns with >=50% gaps: {halfgap}\n")
    out.write(f"All-gap columns: {allgap}\n")

print("Validation completed.")
