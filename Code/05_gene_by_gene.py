#!/usr/bin/env python3
"""Gene-by-gene comparison of the three focal mitogenomes.

Reproduces the numbers in Results 3.6 and Table S3-type summaries:
  * gene length, start and stop codons
  * uncorrected p-distance, transitions/transversions and indels
  * amino-acid differences
  * unique (lineage-specific) nucleotide and amino-acid changes, including codon positions
  * whole-genome divergence outside the control region

The input alignment ``data/three_mitogenomes.aln.fa`` has 18,558 columns and
was produced with MAFFT 7 L-INS-i. Only sites where both sequences have an
unambiguous A/C/G/T are counted in p-distances. Unique nucleotide changes
require unambiguous A/C/G/T in all three sequences.

Usage:
    python code/05_gene_by_gene.py
    python code/05_gene_by_gene.py --realign
"""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from mito_utils import (
    CODE, DATA, OUT, genomes_by_name, mafft, read_fasta_dict, reverse_complement,
    write_csv, write_fasta, zppl_features,
)

FOCAL = ("ZPPL-1", "NC_060625", "KT601071")
TRANSITIONS = {frozenset("AG"), frozenset("CT")}
TAG = {"Z_NC": ("ZPPL-1", "NC_060625"), "Z_KT": ("ZPPL-1", "KT601071"), "NC_KT": ("NC_060625", "KT601071")}


def load_alignment(realign: bool) -> dict[str, str]:
    """Read the archived alignment or rebuild it from the three input genomes."""
    genomes = genomes_by_name()
    records = [(name, genomes[name]) for name in FOCAL]

    def read_and_check(path: Path) -> dict[str, str]:
        alignment = read_fasta_dict(path)
        if (alignment.keys() != set(FOCAL)
                or len({len(seq) for seq in alignment.values()}) != 1
                or any(alignment[name].replace("-", "") != seq for name, seq in records)):
            raise ValueError(f"Invalid focal mitogenome alignment: {path}")
        return {name: alignment[name] for name in FOCAL}

    if not realign:
        return read_and_check(DATA / "three_mitogenomes.aln.fa")

    with TemporaryDirectory(dir=OUT) as directory:
        raw = Path(directory) / "three_mitogenomes.fasta"
        aligned = Path(directory) / "three_mitogenomes.aln.fa"
        write_fasta(raw, records)
        with aligned.open("w", encoding="utf-8") as handle:
            subprocess.run([mafft(), "--localpair", "--maxiterate", "1000", str(raw)],
                           check=True, stdout=handle)
        alignment = read_and_check(aligned)
        aligned.replace(OUT / aligned.name)
    return alignment


def unique_lineage(states: tuple[str, ...]) -> str | None:
    """Return the lineage whose state differs from two matching states."""
    if len(set(states)) == 2:
        return next(name for name, state in zip(FOCAL, states) if states.count(state) == 1)
    return None


def zppl_to_alignment_column(reference: str) -> dict[int, int]:
    """Map a 1-based B. jinggangensis position to a 0-based alignment column."""
    mapping, position = {}, 0
    for column, base in enumerate(reference):
        if base != "-":
            position += 1
            mapping[position] = column
    return mapping


def alignment_to_reference_position(sequence: str) -> list[int]:
    """Map each alignment column to the 1-based position in an ungapped sequence."""
    mapping, position = [], 0
    for base in sequence:
        if base != "-":
            position += 1
        mapping.append(position)
    return mapping


def compare(a: str, b: str) -> dict:
    """Uncorrected p-distance over columns where both sequences are A/C/G/T."""
    same = diff = transitions = transversions = gap_columns = indel_events = 0
    in_gap = False
    for x, y in zip(a, b):
        if x == "-" and y == "-":
            continue
        if x not in "ACGT-" or y not in "ACGT-":
            continue
        if x == "-" or y == "-":
            gap_columns += 1
            if not in_gap:
                indel_events += 1
            in_gap = True
            continue
        in_gap = False
        if x == y:
            same += 1
        else:
            diff += 1
            if frozenset((x, y)) in TRANSITIONS:
                transitions += 1
            else:
                transversions += 1
    compared = same + diff
    return {
        "compared": compared, "diff": diff, "ts": transitions, "tv": transversions,
        "p": diff / compared if compared else float("nan"),
        "indel_events": indel_events, "gap_cols": gap_columns,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--realign", action="store_true", help="rebuild the focal alignment with MAFFT 7 L-INS-i")
    args = parser.parse_args()

    alignment = load_alignment(args.realign)
    zppl, nc, kt = alignment["ZPPL-1"], alignment["NC_060625"], alignment["KT601071"]
    column_of = zppl_to_alignment_column(zppl)
    positions = {"NC_060625": alignment_to_reference_position(nc),
                 "KT601071": alignment_to_reference_position(kt)}

    features = zppl_features()
    features.insert(
        [feature["Gene"] for feature in features].index("trnCys"),
        {"Gene": "OL", "Type": "OL", "Start": 5175, "End": 5203, "Strand": "L"},
    )

    rows = []
    coding_by_gene = {}
    for feature in features:
        start, end = feature["Start"], feature["End"]
        c0, c1 = column_of[start], column_of[end] + 1
        segments = {name: sequence[c0:c1] for name, sequence in alignment.items()}
        ungapped = {name: segment.replace("-", "") for name, segment in segments.items()}

        row = {
            "feature": feature["Gene"], "type": feature["Type"], "strand": feature["Strand"],
            "ZPPL_start": start, "ZPPL_end": end,
            "len_ZPPL": len(ungapped["ZPPL-1"]),
            "len_NC": len(ungapped["NC_060625"]),
            "len_KT": len(ungapped["KT601071"]),
        }
        for accession in ("NC_060625", "KT601071"):
            pos = positions[accession]
            row[f"{accession}_start"] = pos[c0] if segments[accession][0] != "-" else pos[c0] + 1
            row[f"{accession}_end"] = pos[c1 - 1]

        for tag, (x, y) in TAG.items():
            result = compare(segments[x], segments[y])
            row[f"{tag}_diff"] = result["diff"]
            row[f"{tag}_p%"] = round(100 * result["p"], 2)
            row[f"{tag}_ts"] = result["ts"]
            row[f"{tag}_tv"] = result["tv"]
            row[f"{tag}_indels"] = result["indel_events"]
            row[f"{tag}_gapcols"] = result["gap_cols"]

        if feature["Type"] == "PCG":
            coding = {
                name: (reverse_complement(segment) if feature["Strand"] == "L" else segment)
                for name, segment in segments.items()
            }
            coding_by_gene[feature["Gene"]] = coding
            ungapped_coding = {name: sequence.replace("-", "") for name, sequence in coding.items()}
            row["start_codons"] = "/".join(ungapped_coding[name][:3] for name in ("ZPPL-1", "NC_060625", "KT601071"))
            row["stop_codons"] = "/".join(
                (sequence[-3:] if len(sequence) % 3 == 0
                 else sequence[-(len(sequence) % 3):] + "--"[:3 - len(sequence) % 3])
                for sequence in (ungapped_coding[name] for name in ("ZPPL-1", "NC_060625", "KT601071"))
            )
            for tag, (x, y) in TAG.items():
                a, b = coding[x], coding[y]
                amino_acid_differences = 0
                for i in range(0, len(a) - 2, 3):
                    codon_a, codon_b = a[i:i + 3], b[i:i + 3]
                    if len(codon_b) < 3 or any(base not in "ACGT" for base in codon_a + codon_b):
                        continue
                    if CODE[codon_a] != CODE[codon_b] and "*" not in (CODE[codon_a], CODE[codon_b]):
                        amino_acid_differences += 1
                row[f"{tag}_aa_diff"] = amino_acid_differences
        rows.append(row)

    write_csv(OUT / "gene_by_gene_comparison.csv", rows)

    # Whole-genome summaries, with the CR excluded by B. jinggangensis coordinates.
    cr_start = next(feature["Start"] for feature in features if feature["Type"] == "control region")
    cr_start_column = column_of[cr_start]
    summaries = []
    for tag, (x, y) in TAG.items():
        for region, a, b in (
            ("all", alignment[x], alignment[y]),
            (f"coding (1-{cr_start - 1})", alignment[x][:cr_start_column], alignment[y][:cr_start_column]),
            ("CR", alignment[x][cr_start_column:], alignment[y][cr_start_column:]),
        ):
            result = compare(a, b)
            summaries.append({
                "pair": tag, "region": region, "compared_sites": result["compared"],
                "differences": result["diff"], "p_percent": round(100 * result["p"], 3),
                "transitions": result["ts"], "transversions": result["tv"],
                "indel_events": result["indel_events"], "gap_columns": result["gap_cols"],
            })
    write_csv(OUT / "whole_genome_divergence.csv", summaries)

    # Unique nucleotide changes outside the CR.
    nucleotide_singletons = {name: 0 for name in (*FOCAL, "all_three_differ")}
    for states in zip(zppl[:cr_start_column], nc[:cr_start_column], kt[:cr_start_column]):
        if any(base not in "ACGT" for base in states) or len(set(states)) == 1:
            continue
        nucleotide_singletons[unique_lineage(states) or "all_three_differ"] += 1

    # Unique changes across the 13 PCGs, using each gene's coding strand and frame.
    codon_position_singletons = {name: [0, 0, 0] for name in FOCAL}
    amino_acid_singletons = {name: 0 for name in FOCAL}
    amino_acid_rows = []
    for gene, coding in coding_by_gene.items():
        reference_position = 0
        for states in zip(*(coding[name] for name in FOCAL)):
            if states[0] == "-":
                continue
            codon_position = reference_position % 3
            reference_position += 1
            if any(base not in "ACGT" for base in states):
                continue
            lineage = unique_lineage(states)
            if lineage:
                codon_position_singletons[lineage][codon_position] += 1

        for i in range(0, len(coding["ZPPL-1"]) - 2, 3):
            codons = {name: sequence[i:i + 3] for name, sequence in coding.items()}
            if any(len(codon) < 3 or any(base not in "ACGT" for base in codon) for codon in codons.values()):
                continue
            amino_acids = {name: CODE[codon] for name, codon in codons.items()}
            if "*" in amino_acids.values() or len(set(amino_acids.values())) == 1:
                continue
            z, n, k = amino_acids["ZPPL-1"], amino_acids["NC_060625"], amino_acids["KT601071"]
            lineage = unique_lineage((z, n, k))
            if lineage:
                amino_acid_singletons[lineage] += 1
            amino_acid_rows.append({
                "gene": gene, "codon": i // 3 + 1,
                "ZPPL-1": f"{codons['ZPPL-1']}({z})",
                "NC_060625": f"{codons['NC_060625']}({n})",
                "KT601071": f"{codons['KT601071']}({k})",
                "lineage": lineage or "all",
            })
    write_csv(OUT / "unique_amino_acid_changes.csv", amino_acid_rows)

    codon_position_rows = []
    for lineage, (first, second, third) in codon_position_singletons.items():
        total = first + second + third
        codon_position_rows.append({
            "lineage": lineage, "PCG_singletons": total,
            "codon_pos1": first, "codon_pos2": second, "codon_pos3": third,
            "pct_pos3": round(100 * third / total, 1) if total else None,
            "aa_singletons": amino_acid_singletons[lineage],
            "nt_singletons_outside_CR": nucleotide_singletons[lineage],
        })
    write_csv(OUT / "unique_changes_by_codon_position.csv", codon_position_rows)

    with open(OUT / "unique_changes.txt", "w", encoding="utf-8") as handle:
        handle.write(f"Nucleotide singletons outside the CR (ZPPL-1 positions 1-{cr_start - 1}; "
                     f"alignment columns 1-{cr_start_column}):\n")
        for name, value in nucleotide_singletons.items():
            handle.write(f"  {name}: {value}\n")
        handle.write("\nAmino-acid singletons across the 13 PCGs:\n")
        for name, value in amino_acid_singletons.items():
            handle.write(f"  {name}: {value}\n")

    print(f"Wrote gene-by-gene tables to {OUT}")
    print(f"  features: {len(rows)}; unique nucleotide changes: {nucleotide_singletons}")
    print(f"  unique amino-acid changes: {amino_acid_singletons}")


if __name__ == "__main__":
    main()
