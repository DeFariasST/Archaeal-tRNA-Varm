#!/usr/bin/env python3

from pathlib import Path
import re
import csv

BASE = Path(".")
GENOME_DIR = BASE / "00_genomes"
SCAN_DIR = BASE / "01_trnascan"
OUT_DIR = BASE / "02_sequences"

OUT_DIR.mkdir(exist_ok=True)

def read_fasta(path):
    seqs = {}
    name = None
    parts = []

    with open(path) as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts).upper()

                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)

        if name is not None:
            seqs[name] = "".join(parts).upper()

    return seqs


def revcomp(seq):
    table = str.maketrans(
        "ACGTRYMKBDHVacgtrymkbdhv",
        "TGCAYRKMVHDBtgcayrkmvhdb"
    )
    return seq.translate(table)[::-1]


def parse_coord_list(value):
    if value == "0":
        return []

    return [int(x) for x in value.split(",")]


def find_truncations(struct_file):
    """
    Detecta automaticamente chamadas marcadas pelo
    tRNAscan-SE como 'Possible truncation'.
    """
    trunc = set()
    current = None

    pattern = re.compile(r'^(\S+)\.trna(\d+)\s+\(')

    with open(struct_file) as f:
        for line in f:
            m = pattern.match(line)

            if m:
                current = (m.group(1), int(m.group(2)))

            elif "Possible truncation" in line and current:
                trunc.add(current)

    return trunc


records = []
excluded = []

for out_file in sorted(SCAN_DIR.glob("*.out")):

    species = out_file.stem

    genome_file = GENOME_DIR / f"{species}.fna"
    struct_file = SCAN_DIR / f"{species}.struct"

    if not genome_file.exists():
        raise FileNotFoundError(
            f"Genome not found: {genome_file}"
        )

    genomes = read_fasta(genome_file)

    truncations = (
        find_truncations(struct_file)
        if struct_file.exists()
        else set()
    )

    with open(out_file) as f:

        for line in f:

            fields = line.split()

            if len(fields) < 9:
                continue

            try:
                trna_number = int(fields[1])
                start = int(fields[2])
                end = int(fields[3])
            except ValueError:
                continue

            seqid = fields[0]
            aa = fields[4]
            anticodon = fields[5]
            intron_start_field = fields[6]
            intron_end_field = fields[7]
            score = float(fields[8])

            note = " ".join(fields[9:]) if len(fields) > 9 else ""

            if aa not in ("Leu", "Ser"):
                continue

            key = (seqid, trna_number)

            reason = None

            if "pseudo" in note.lower():
                reason = "pseudogene"

            elif key in truncations:
                reason = "possible_truncation"

            if reason:
                excluded.append([
                    species,
                    seqid,
                    trna_number,
                    aa,
                    anticodon,
                    start,
                    end,
                    score,
                    reason
                ])
                continue

            if seqid not in genomes:
                raise RuntimeError(
                    f"{seqid} not found in {genome_file}"
                )

            genomic_seq = genomes[seqid]

            low = min(start, end)
            high = max(start, end)

            intron_starts = parse_coord_list(
                intron_start_field
            )
            intron_ends = parse_coord_list(
                intron_end_field
            )

            if len(intron_starts) != len(intron_ends):
                raise RuntimeError(
                    f"Intron mismatch: {species} "
                    f"tRNA{trna_number}"
                )

            intron_positions = set()
            intron_length = 0

            for a, b in zip(intron_starts, intron_ends):

                ilow = min(a, b)
                ihigh = max(a, b)

                intron_length += ihigh - ilow + 1

                intron_positions.update(
                    range(ilow, ihigh + 1)
                )

            mature = "".join(
                genomic_seq[pos - 1]
                for pos in range(low, high + 1)
                if pos not in intron_positions
            )

            strand = "+"

            if start > end:
                mature = revcomp(mature)
                strand = "-"

            genomic_length = high - low + 1

            header = (
                f"{species}|{aa}|{anticodon}|"
                f"tRNA{trna_number}"
            )

            records.append({
                "species": species,
                "seqid": seqid,
                "trna_number": trna_number,
                "type": aa,
                "anticodon": anticodon,
                "start": start,
                "end": end,
                "strand": strand,
                "genomic_length": genomic_length,
                "intron_length": intron_length,
                "mature_length": len(mature),
                "score": score,
                "header": header,
                "sequence": mature
            })


# FASTA separados
for aa in ("Leu", "Ser"):

    fasta_file = OUT_DIR / f"{aa}_new.fasta"

    with open(fasta_file, "w") as out:

        for r in records:

            if r["type"] != aa:
                continue

            out.write(f">{r['header']}\n")
            out.write(f"{r['sequence']}\n")


# FASTA combinado
with open(OUT_DIR / "Leu_Ser_new.fasta", "w") as out:

    for r in records:
        out.write(f">{r['header']}\n")
        out.write(f"{r['sequence']}\n")


# QC
qc_fields = [
    "species",
    "seqid",
    "trna_number",
    "type",
    "anticodon",
    "start",
    "end",
    "strand",
    "genomic_length",
    "intron_length",
    "mature_length",
    "score"
]

with open(
    OUT_DIR / "new_trnas_QC.tsv",
    "w",
    newline=""
) as out:

    writer = csv.DictWriter(
        out,
        fieldnames=qc_fields,
        delimiter="\t",
        extrasaction="ignore"
    )

    writer.writeheader()

    for r in records:
        writer.writerow(r)


# Excluídos
with open(
    OUT_DIR / "excluded_trnas.tsv",
    "w",
    newline=""
) as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "species",
        "seqid",
        "trna_number",
        "type",
        "anticodon",
        "start",
        "end",
        "score",
        "reason"
    ])

    writer.writerows(excluded)


# Resumo
print()
print("=== FINAL COUNTS ===")

for aa in ("Leu", "Ser"):
    n = sum(r["type"] == aa for r in records)
    print(f"{aa}: {n}")

print(f"Total: {len(records)}")

print()
print("=== BY SPECIES ===")

species_names = sorted(
    set(r["species"] for r in records)
)

for sp in species_names:

    leu = sum(
        r["species"] == sp and r["type"] == "Leu"
        for r in records
    )

    ser = sum(
        r["species"] == sp and r["type"] == "Ser"
        for r in records
    )

    print(f"{sp}\tLeu={leu}\tSer={ser}")

print()
print("=== EXCLUDED ===")

for x in excluded:
    print(
        f"{x[0]}\t{x[3]}-{x[4]}\t"
        f"tRNA{x[2]}\t{x[8]}"
    )
