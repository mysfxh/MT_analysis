"""Shared helpers for the B. jinggangensis mitogenome analyses.

All paths are resolved relative to the repository root, so the scripts can be
run from any working directory:

    python code/01_characterization.py

Data live in ``data/`` and results are written to ``results/``.
"""
from __future__ import annotations

import csv
import os
import re
import shutil
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# Genetic code (vertebrate mitochondrial, NCBI translation table 2)
# ---------------------------------------------------------------------------
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG"
CODE: dict[str, str] = {
    a + b + c: _AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}
# AGA and AGG are stops in vertebrate mitochondria.
CODE.update({"TGA": "W", "ATA": "M", "AGA": "*", "AGG": "*"})
_COMPLEMENT = str.maketrans("ACGTRYMKSWBDHVNacgtrymkswbdhvn", "TGCAYRKMSWVHDBNtgcayrkmswvhdbn")


def translate(seq: str) -> str:
    """Translate a nucleotide sequence with the vertebrate mitochondrial code."""
    return "".join(CODE.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def reverse_complement(seq: str) -> str:
    return seq[::-1].translate(_COMPLEMENT)


def sense_codon_counts(sequences: dict[str, str]) -> Counter[str]:
    """Count unambiguous sense codons in separately framed coding sequences."""
    counts: Counter[str] = Counter()
    for sequence in sequences.values():
        for i in range(0, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]
            if CODE.get(codon, "*") != "*":
                counts[codon] += 1
    return counts


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """Read a FASTA file into ``[(header, sequence), ...]`` (uppercase)."""
    records: list[list[str]] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                records.append([line[1:], ""])
            elif records:
                records[-1][1] += line.upper()
    return [(header, seq) for header, seq in records]


def read_fasta_dict(path: str | Path) -> dict[str, str]:
    return {header: seq for header, seq in read_fasta(path)}


def write_fasta(path: str | Path, records: list[tuple[str, str]], width: int = 70) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")


def write_csv(path: str | Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    """Write a list of dictionaries as a CSV file (UTF-8, no BOM)."""
    rows = list(rows)
    if not rows:
        return
    fieldnames = fieldnames or list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


# Short aliases kept for compatibility with the original analysis scripts.
rd = read_fasta
wf = write_fasta
tr = translate


def read_csv(path: str | Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


# ---------------------------------------------------------------------------
# Taxa used in the paper
# ---------------------------------------------------------------------------
ACC = {
    "PZ542250.1": "Megophrys carinense",
    "PZ240004.1": "Megophrys maosonensis",
    "PZ130025.1": "Boulenophrys sanmingensis",
    "PX652175.1": "Boulenophrys xianjuensis",
    "OQ830573.1": "Panophrys tuberogranulata",
    "OQ830572.1": "Boulenophrys sangzhiensis",
    "OR529440.1": "Boulenophrys boettgeri",
    "OR522721.1": "Boulenophrys kuatunensis",
    "NC_081000.1": "Boulenophrys baishanzuensis",
    "ON646614.1": "Boulenophrys spinata",
    "NC_060625.1": "Megophrys sp. HW-2022",
    "NC_018785.1": "Megophrys shapingensis",
    "MZ364157.1": "Megophrys gigantica",
    "KT601071.1": "Megophrys sp. FH-2015",
    "KP728257.1": "Megophrys omeimontis",
    "NC_008144.1": "Pelobates cultripes",
    "NC_031411.1": "Leptobrachium leishanense",
    "NC_057468.1": "Leptobrachium liui",
    "NC_020610.1": "Leptobrachella oshanensis",
    "NC_088425.1": "Leptobrachella alpina",
    "NC_030605.1": "Oreolalax major",
    "NC_031426.1": "Scutiger ningshanensis",
}

INGROUP = [
    "PZ542250.1", "PZ240004.1", "PZ130025.1", "PX652175.1", "OQ830573.1",
    "OQ830572.1", "OR529440.1", "OR522721.1", "NC_081000.1", "ON646614.1",
    "NC_060625.1", "NC_018785.1", "MZ364157.1", "KT601071.1", "KP728257.1",
]
OUTGROUP3 = ["NC_008144.1", "NC_031411.1", "NC_088425.1"]
PCG = ["ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3",
       "ND4L", "ND4", "ND5", "ND6", "CYTB"]


def label(accession: str) -> str:
    """Software-safe label used in alignments and tree files."""
    if accession == "ZPPL-1":
        return "ZPPL-1"
    return ACC[accession].replace(". ", "_").replace(" ", "_") + "_" + re.sub(r"\.\d+$", "", accession)


def display_name(accession: str) -> str:
    """Readable species name used in tables."""
    if accession == "ZPPL-1":
        return "ZPPL-1 (this study)"
    return ACC[accession]


# ---------------------------------------------------------------------------
# Annotation helpers
# ---------------------------------------------------------------------------
TYPE_CODE = {"PCG": "C", "rRNA": "r", "tRNA": "t", "control region": "D", "OL": "O"}


def zppl() -> tuple[str, list[tuple]]:
    """Return the B. jinggangensis sequence and feature tuples.

    Feature tuple: ``(gene, type_code, start, end, strand, anticodon)`` with
    1-based inclusive coordinates and strand ``+``/``-``.
    """
    seq = read_fasta_dict(DATA / "mitogenome.fasta")["ZPPL"]
    features = []
    for row in read_csv(DATA / "gene_coordinates.csv"):
        features.append((
            row["Gene"],
            TYPE_CODE[row["Type"]],
            int(row["Start"]),
            int(row["End"]),
            "+" if row["Strand"] == "H" else "-",
            row.get("Anticodon", ""),
        ))
    features.sort(key=lambda item: item[2])
    return seq, features


def zppl_features() -> list[dict]:
    """Annotation table as a list of dictionaries (for the CR-element script)."""
    rows = read_csv(DATA / "gene_coordinates.csv")
    for row in rows:
        row["Start"] = int(row["Start"])
        row["End"] = int(row["End"])
    return rows


def norm_feat(feature_type: str, name: str) -> str:
    """Normalise GenBank feature names to the names used throughout the paper."""
    name = name.upper().replace("_", " ")
    if feature_type == "D":
        return "CR"
    if feature_type == "r":
        if "12" in name or name.startswith("S-") or "SMALL" in name or name in ("RRNS", "S RRNA"):
            return "12S"
        return "16S"
    if feature_type == "t":
        return "trn" + name.split("-")[-1][:3] if "-" in name else name
    mapping = {
        "NADH DEHYDROGENASE SUBUNIT 1": "ND1", "NADH DEHYDROGENASE SUBUNIT 2": "ND2",
        "NADH DEHYDROGENASE SUBUNIT 3": "ND3", "NADH DEHYDROGENASE SUBUNIT 4": "ND4",
        "NADH DEHYDROGENASE SUBUNIT 4L": "ND4L", "NADH DEHYDROGENASE SUBUNIT 5": "ND5",
        "NADH DEHYDROGENASE SUBUNIT 6": "ND6", "CYTOCHROME C OXIDASE SUBUNIT I": "COX1",
        "CYTOCHROME C OXIDASE SUBUNIT II": "COX2", "CYTOCHROME C OXIDASE SUBUNIT III": "COX3",
        "ATP SYNTHASE F0 SUBUNIT 8": "ATP8", "ATP SYNTHASE F0 SUBUNIT 6": "ATP6",
        "CYTOCHROME B": "CYTB",
    }
    alias = {"NAD1": "ND1", "NAD2": "ND2", "NAD3": "ND3", "NAD4": "ND4", "NAD4L": "ND4L",
             "NAD5": "ND5", "NAD6": "ND6", "COI": "COX1", "COII": "COX2", "COIII": "COX3",
             "COB": "CYTB", "CYB": "CYTB"}
    return mapping.get(name, alias.get(name, name.upper() if name in ("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB") else name))


def load_features() -> dict[str, list[tuple]]:
    """Parse ``data/features.txt`` into ``{accession: [(name, type, start, end, strand)]}``."""
    features: dict[str, list[tuple]] = {}
    with open(DATA / "features.txt", encoding="utf-8") as handle:
        for line in handle:
            accession, *items = line.split()
            parsed = []
            for item in items:
                feature_type, name, coords, strand = item.split(":")
                numbers = [int(value) for value in coords.split(".")]
                parsed.append((norm_feat(feature_type, name), feature_type, numbers[0], numbers[-1], strand, ""))
            features[accession] = parsed
    return features


def genomes() -> dict[str, str]:
    """Return ``{accession: mitogenome sequence}`` for the locally available taxa."""
    by_name = {header.strip(): seq for header, seq in read_fasta(DATA / "mitogenome.fasta")}
    result = {accession: by_name[name] for accession, name in ACC.items() if name in by_name}
    for header, seq in read_fasta(DATA / "sp_mitogenomes.fasta"):
        match = re.search(r"(NC_\d+\.\d|KT\d+\.\d)$", header)
        if match:
            result[match.group(1)] = seq
    return result


def genomes_by_name() -> dict[str, str]:
    """Return ``{species name or accession: mitogenome sequence}``.

    This mirrors the keying used by the original comparative scripts: the
    GenBank sequences are keyed by their species name, while the two focal
    GenBank mitogenomes are keyed by accession.
    """
    genomes_ = read_fasta_dict(DATA / "mitogenome.fasta")
    genomes_["ZPPL-1"] = genomes_.pop("ZPPL")
    for header, seq in read_fasta(DATA / "sp_mitogenomes.fasta"):
        if "NC_060625" in header:
            genomes_["NC_060625"] = seq
        elif "KT601071" in header:
            genomes_["KT601071"] = seq
    return genomes_


def extract(seq: str, start: int, end: int, strand: str) -> str:
    """Extract a 1-based inclusive interval, reverse-complementing if needed."""
    fragment = seq[start - 1:end]
    return reverse_complement(fragment) if strand == "-" else fragment


def pcg_sequences(seq: str, features: list[tuple]) -> dict[str, str]:
    """Coding sequences of the 13 PCGs, frame-trimmed and without stop codons."""
    sequences: dict[str, str] = {}
    for name, kind, start, end, strand, _ in features:
        if kind != "C":
            continue
        coding = extract(seq, start, end, strand)
        coding = coding[:len(coding) - len(coding) % 3]
        if translate(coding[-3:]) == "*":
            coding = coding[:-3]
        sequences[name] = coding
    return sequences


def composition(seq: str) -> dict:
    """Base composition and skews (percentages for A/T/G/C/AT/GC)."""
    seq = seq.upper()
    counts = {base: seq.count(base) for base in "ACGT"}
    total = sum(counts.values())
    at = counts["A"] + counts["T"]
    gc = counts["G"] + counts["C"]
    return {
        "Length": len(seq),
        "A": 100 * counts["A"] / total,
        "T": 100 * counts["T"] / total,
        "G": 100 * counts["G"] / total,
        "C": 100 * counts["C"] / total,
        "AT": 100 * at / total,
        "GC": 100 * gc / total,
        "AT_skew": (counts["A"] - counts["T"]) / at,
        "GC_skew": (counts["G"] - counts["C"]) / gc,
    }


# ---------------------------------------------------------------------------
# External programs
# ---------------------------------------------------------------------------
def find_program(*names: str) -> str:
    """Find an executable on PATH or via an environment variable."""
    for name in names:
        env = os.environ.get(name.upper().replace("-", "_") + "_BIN")
        if env:
            return env
        path = shutil.which(name)
        if path:
            return path
    raise SystemExit(
        "Cannot find " + names[0] + " on PATH. Install it or set "
        + names[0].upper().replace("-", "_") + "_BIN to its full path."
    )


def mafft() -> str:
    return find_program("mafft", "mafft-linsi")


def trimal() -> str:
    return find_program("trimal")


def trf() -> str:
    return find_program("trf", "trf409.linux64", "trf409.macosx", "trf409.dos64.exe")


# Uppercase aliases used by the original pipeline scripts.
MAFFT = mafft
TRIMAL = trimal
TRF = trf
