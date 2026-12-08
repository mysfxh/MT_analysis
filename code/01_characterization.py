#!/usr/bin/env python3
"""Genome organization, base composition, codon usage and RSCU.

Reproduces:
  Table 1  Gene organization of the B. jinggangensis mitogenome
  Table 2  Base composition of the different regions
  Table S1 (composition columns)  Length, A+T and skews of the 19 mitogenomes
  Fig. 2   RSCU values of the 13 PCGs

Usage:
    python code/01_characterization.py
"""
from __future__ import annotations

import argparse

from mito_utils import (
    ACC, CODE, DATA, INGROUP, OUTGROUP3, OUT, PCG, composition, extract, genomes,
    load_features, pcg_sequences, read_csv, read_fasta, sense_codon_counts,
    translate, write_csv, zppl,
)

TYPE_NAME = {"C": "PCG", "r": "rRNA", "t": "tRNA", "D": "control region", "O": "OL"}
# The origin of L-strand replication is not in the GenBank annotation table.
OL = ("OL", "O", 5175, 5203, "-", "")


def _with_ol(features: list[tuple]) -> list[tuple]:
    if any(item[1] == "O" for item in features):
        return features
    return sorted(features + [OL], key=lambda item: item[2])


def gene_organization(seq: str, features: list[tuple]) -> list[dict]:
    """Table 1: one row per gene, with spacer, anticodon and start/stop codons."""
    rows = []
    previous_end = 0
    ordered = _with_ol(features)
    for index, (name, kind, start, end, strand, anticodon) in enumerate(ordered):
        size = end - start + 1
        spacer = start - previous_end - 1 if previous_end and kind != "O" else 0
        row = {
            "Gene": name,
            "Type": TYPE_NAME[kind],
            "Start": start,
            "End": end,
            "Length_bp": size,
            "Strand": "—" if kind == "D" else ("H" if strand == "+" else "L"),
            "Spacer_nt": spacer,
            "Spacer_after_nt": (
                ordered[index + 1][2] - end - 1
                if index + 1 < len(ordered)
                else ordered[0][2] + len(seq) - end - 1
            ),
            "Anticodon": anticodon,
            "Start_codon": "",
            "Stop_codon": "",
        }
        if kind == "C":
            coding = extract(seq, start, end, strand)
            row["Start_codon"] = coding[:3]
            remainder = len(coding) % 3
            if remainder == 0:
                row["Stop_codon"] = coding[-3:]
                if translate(coding[-3:]) != "*":
                    row["Stop_codon"] += "(?)"
            elif remainder == 1:
                row["Stop_codon"] = coding[-1:] + "--"
            else:
                row["Stop_codon"] = coding[-remainder:] + "-"
        rows.append(row)
        # OL occupies an intergenic spacer and is listed as a separate feature.
        if kind != "O":
            previous_end = max(previous_end, end)
    return rows


def region_composition(seq: str, features: list[tuple]) -> list[dict]:
    """Table 2: base composition of the whole genome and of each region class."""
    def selected(kind: str, strand: str | None = None):
        return [f for f in features if f[1] == kind and (strand is None or f[4] == strand)]

    pcg_seqs = pcg_sequences(seq, features)
    all_pcg = "".join(pcg_seqs[gene] for gene in PCG)

    regions = {
        "Whole genome": seq,
        "PCGs (all)": all_pcg,
        "PCGs 1st codon": all_pcg[0::3],
        "PCGs 2nd codon": all_pcg[1::3],
        "PCGs 3rd codon": all_pcg[2::3],
        "PCGs (H-strand, 12)": "".join(pcg_seqs[gene] for gene in PCG if gene != "ND6"),
        "ND6 (L-strand)": pcg_seqs["ND6"],
        "rRNAs": "".join(extract(seq, a, b, st) for _, _, a, b, st, _ in selected("r")),
        "12S rRNA": "".join(extract(seq, a, b, st) for n, _, a, b, st, _ in selected("r") if n == "12S"),
        "16S rRNA": "".join(extract(seq, a, b, st) for n, _, a, b, st, _ in selected("r") if n == "16S"),
        "tRNAs": "".join(extract(seq, a, b, st) for _, _, a, b, st, _ in selected("t")),
        "Control region": "".join(extract(seq, a, b, st) for _, _, a, b, st, _ in selected("D")),
    }
    return [{"Region": name, **composition(region)} for name, region in regions.items()]


def comparative_composition(seq: str, features: list[tuple]) -> list[dict]:
    """Table S1: length, A+T, skews, PCG/rRNA A+T and CR length for all taxa."""
    feature_table = load_features()
    genome_table = genomes()
    partial_sequence = read_fasta(DATA / "KP728257.1.fasta")[0][1]
    genome_table["KP728257.1"] = partial_sequence

    pcg = "".join(pcg_sequences(seq, features).values())
    rrna = "".join(
        extract(seq, a, b, st) for n, t, a, b, st, _ in features if t == "r"
    )
    cr = [b - a + 1 for n, t, a, b, st, _ in features if t == "D"]
    rows = [{
        "Taxon": "ZPPL-1 (this study)",
        "Accession": "QB030438",
        "Length": len(seq),
        "AT": composition(seq)["AT"],
        "AT_skew": composition(seq)["AT_skew"],
        "GC_skew": composition(seq)["GC_skew"],
        "PCG_AT": composition(pcg)["AT"],
        "rRNA_AT": composition(rrna)["AT"],
        "CR_length": sum(cr) if cr else None,
    }]

    for accession in INGROUP + OUTGROUP3:
        other = genome_table[accession]
        other_features = feature_table[accession]
        other_pcg = "".join(pcg_sequences(other, other_features).values())
        other_rrna = "".join(extract(other, a, b, st) for n, t, a, b, st, _ in other_features if t == "r")
        other_cr = [b - a + 1 for n, t, a, b, st, _ in other_features if t == "D"]
        comp = composition(other)
        rows.append({
            "Taxon": ACC[accession] + (" (outgroup)" if accession in OUTGROUP3 else ""),
            "Accession": accession,
            "Length": comp["Length"],
            "AT": comp["AT"],
            "AT_skew": comp["AT_skew"],
            "GC_skew": comp["GC_skew"],
            "PCG_AT": composition(other_pcg)["AT"],
            "rRNA_AT": composition(other_rrna)["AT"],
            "CR_length": sum(other_cr) if other_cr else None,
        })
    return rows


def codon_usage(seq: str, features: list[tuple]) -> list[dict]:
    """Fig. 2 data: codon counts and RSCU for the 13 PCGs (stop codons excluded)."""
    counts = sense_codon_counts(pcg_sequences(seq, features))
    total_codons = sum(counts.values())
    split_families = {("L", "CT"): "Leu1", ("L", "TT"): "Leu2",
                      ("S", "AG"): "Ser1", ("S", "TC"): "Ser2"}
    families: dict[tuple[str, str], list[str]] = {}
    for amino_acid, codon in sorted((aa, c) for c, aa in CODE.items() if aa != "*"):
        name = split_families.get((amino_acid, codon[:2]), amino_acid)
        families.setdefault((amino_acid, name), []).append(codon)

    rows = []
    for (amino_acid, name), family in families.items():
        family_total = sum(counts[codon] for codon in family)
        for codon in family:
            rows.append({
                "AminoAcid": amino_acid,
                "Codon": codon,
                "Count": counts[codon],
                "RSCU": counts[codon] * len(family) / family_total if family_total else 0.0,
                "Percent": 100 * counts[codon] / total_codons if total_codons else 0.0,
                "CodonFamily": name,
            })
    return rows


def round_rows(rows: list[dict], digits: int = 3) -> list[dict]:
    out = []
    for row in rows:
        out.append({
            key: round(value, digits) if isinstance(value, float) else value
            for key, value in row.items()
        })
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--digits", type=int, default=3, help="decimal places for numeric output (default: 3)")
    args = parser.parse_args()

    seq, features = zppl()

    write_csv(OUT / "Table1_gene_organization.csv", gene_organization(seq, features))
    write_csv(OUT / "Table2_base_composition.csv", round_rows(region_composition(seq, features), args.digits))
    write_csv(OUT / "mitogenome_summary.csv", round_rows(comparative_composition(seq, features), args.digits))
    write_csv(OUT / "Fig2_RSCU.csv", round_rows(codon_usage(seq, features), args.digits))

    print(f"Wrote 4 tables to {OUT}")
    for name in ("Table1_gene_organization.csv", "Table2_base_composition.csv",
                 "mitogenome_summary.csv", "Fig2_RSCU.csv"):
        rows = read_csv(OUT / name)
        print(f"  {name}: {len(rows)} rows")


if __name__ == "__main__":
    main()
