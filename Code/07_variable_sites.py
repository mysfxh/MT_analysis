#!/usr/bin/env python3
"""Variable and parsimony-informative sites per gene.

Reproduces Table S3. Gaps and ambiguous bases are treated as missing; mean
uncorrected p-distances are calculated among Megophryinae only, over sites
where both sequences have an unambiguous nucleotide.

Usage:
    python code/07_variable_sites.py
"""
from __future__ import annotations

import itertools
from collections import Counter

from mito_utils import DATA, OUT, read_fasta_dict, write_csv

GENE_ORDER = ["ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3",
              "ND4L", "ND4", "ND5", "ND6", "CYTB", "12S", "16S"]
OUTGROUPS = ("Pelobates", "Leptobrachium", "Leptobrachella")


def site_statistics(sequences: list[str]) -> tuple[int, int, int]:
    """Conserved, variable and parsimony-informative sites."""
    conserved = variable = informative = 0
    for column in zip(*sequences):
        bases = [base for base in column if base in "ACGT"]
        if len(bases) < 2:
            continue
        counts = Counter(bases)
        if len(counts) == 1:
            conserved += 1
        else:
            variable += 1
            if sum(1 for count in counts.values() if count >= 2) >= 2:
                informative += 1
    return conserved, variable, informative


def main() -> None:
    rows = []
    for gene in GENE_ORDER:
        alignment = read_fasta_dict(DATA / "aligned" / f"{gene}_trim.fasta")
        sequences = list(alignment.values())
        length = len(sequences[0])
        ingroup = [sequence for name, sequence in alignment.items() if not name.startswith(OUTGROUPS)]

        conserved, variable, informative = site_statistics(sequences)
        _, ingroup_variable, ingroup_informative = site_statistics(ingroup)

        distances = []
        for a, b in itertools.combinations(ingroup, 2):
            compared = differences = 0
            for x, y in zip(a, b):
                if x in "ACGT" and y in "ACGT":
                    compared += 1
                    differences += x != y
            if compared:
                distances.append(differences / compared)

        rows.append({
            "gene": gene,
            "taxa": len(sequences),
            "aligned_length": length,
            "conserved": conserved,
            "variable": variable,
            "parsimony_informative": informative,
            "Pi_%": round(100 * informative / length, 1),
            "Megophryinae_variable": ingroup_variable,
            "Megophryinae_Pi": ingroup_informative,
            "Megophryinae_mean_p_%": round(100 * sum(distances) / len(distances), 2),
        })

    write_csv(OUT / "TableS3_variable_sites.csv", rows)
    print(f"Wrote {OUT / 'TableS3_variable_sites.csv'}")
    for row in sorted(rows, key=lambda r: -r["Megophryinae_mean_p_%"]):
        print(f"  {row['gene']:5s} aligned {row['aligned_length']:5d}  "
              f"Pi {row['Pi_%']:4.1f}%  mean p {row['Megophryinae_mean_p_%']:.2f}%")


if __name__ == "__main__":
    main()
