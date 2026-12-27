#!/usr/bin/env python3

from pathlib import Path

indir = Path("02_sequences")

def read_fasta(path):
    name = None
    seq = []

    with open(path) as f:
        for line in f:
            line = line.strip()

            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)

                name = line[1:]
                seq = []

            elif line:
                seq.append(line)

        if name is not None:
            yield name, "".join(seq)


def process(infile, outfile):

    total = 0
    removed = 0

    with open(outfile, "w") as out:

        for name, seq in read_fasta(infile):

            total += 1
            seq = seq.upper()

            had_cca = seq.endswith("CCA")

            if had_cca:
                seq = seq[:-3]
                removed += 1

            out.write(f">{name}\n{seq}\n")

    print(
        f"{infile.name}: "
        f"{total} sequences; "
        f"CCA removed from {removed}"
    )


process(
    indir / "Leu_new.fasta",
    indir / "Leu_new_noCCA.fasta"
)

process(
    indir / "Ser_new.fasta",
    indir / "Ser_new_noCCA.fasta"
)

process(
    indir / "Leu_Ser_new.fasta",
    indir / "Leu_Ser_new_noCCA.fasta"
)
