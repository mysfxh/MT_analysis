#!/usr/bin/env python3
"""Amino-acid composition of the 13 PCGs in the three focal mitogenomes.

Reproduces Table S2/S4-type statistics quoted in the Results (Leu, Ile, Ala,
Ser and Cys frequencies). Stop codons and ambiguous codons are excluded.

Usage:
    python code/03_amino_acid_composition.py
"""
from __future__ import annotations

from mito_utils import CODE, DATA, OUT, pcg_sequences, read_fasta, sense_codon_counts, zppl, write_csv

AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "M": "Met",
    "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr",
    "V": "Val", "K": "Lys",
}


def count_amino_acids(sequences: dict[str, str]) -> dict[str, int]:
    counts = {amino_acid: 0 for amino_acid in AA3}
    for codon, count in sense_codon_counts(sequences).items():
        counts[CODE[codon]] += count
    return counts


def main() -> None:
    seq, features = zppl()
    focal = {"B_jinggangensis": pcg_sequences(seq, features)}

    genbank = read_fasta(DATA / "PCGs_all.fasta")
    for accession in ("NC_060625", "KT601071"):
        focal[accession] = {
            header.split("|")[0]: sequence
            for header, sequence in genbank
            if accession in header
        }

    counts = {name: count_amino_acids(sequences) for name, sequences in focal.items()}
    totals = {name: sum(values.values()) for name, values in counts.items()}
    rows = []
    for amino_acid in sorted(AA3, key=lambda aa: -counts["B_jinggangensis"][aa]):
        rows.append({
            "amino_acid": AA3[amino_acid],
            **{f"{name}_count": counts[name][amino_acid] for name in counts},
            **{f"{name}_%": round(100 * counts[name][amino_acid] / totals[name], 2) for name in counts},
        })

    write_csv(OUT / "amino_acid_composition.csv", rows)
    print(f"Wrote {OUT / 'amino_acid_composition.csv'}")
    for name, total in totals.items():
        print(f"  {name}: {total} codons")
    top = rows[:5]
    print("  most frequent in B. jinggangensis: " +
          ", ".join(f"{row['amino_acid']} {row['B_jinggangensis_%']}%" for row in top))


if __name__ == "__main__":
    main()
