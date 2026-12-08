"""Build the 13-PCG and 13-PCG + 2-rRNA matrices for the 19 study mitogenomes."""
import argparse
import os
import re
import subprocess
from pathlib import Path
from shutil import copyfile

from mito_utils import (
    DATA, INGROUP, OUT, OUTGROUP3, PCG, extract, genomes, label, load_features,
    mafft, read_fasta, read_fasta_dict, translate, trimal, write_fasta, zppl,
)

RRNA = ["12S", "16S"]
GENES = PCG + RRNA
PARTIAL = "KP728257.1"
TAXA = ["ZPPL-1"] + [label(acc) for acc in INGROUP + OUTGROUP3]


def clean_cds(sequence):
    sequence = sequence[:len(sequence) - len(sequence) % 3]
    return sequence[:-3] if translate(sequence[-3:]) == "*" else sequence


def gene_sequences(genes=GENES):
    annotations = load_features()
    reference_genomes = genomes()
    focal_sequence, focal_features = zppl()
    data = {gene: {} for gene in genes}
    sources = [("ZPPL-1", focal_sequence, focal_features)]
    sources += [
        (label(acc), reference_genomes[acc], annotations[acc])
        for acc in INGROUP + OUTGROUP3 if acc != PARTIAL
    ]
    if any(gene in RRNA for gene in genes):
        [(header, partial_sequence)] = read_fasta(DATA / f"{PARTIAL}.fasta")
        if header.split()[0] != PARTIAL:
            raise ValueError(f"Expected the deposited {PARTIAL} sequence, found {header}")
        partial_rrna = [feature for feature in annotations[PARTIAL] if feature[1] == "r"]
        sources.append((label(PARTIAL), partial_sequence, partial_rrna))

    for taxon, sequence, features in sources:
        for gene, kind, start, end, strand, _ in features:
            if gene not in data or taxon in data[gene]:
                continue
            if not 1 <= start <= end <= len(sequence):
                raise ValueError(f"{gene} {taxon} has invalid annotated coordinates: {start}–{end}")
            fragment = extract(sequence, start, end, strand)
            data[gene][taxon] = clean_cds(fragment) if kind == "C" else fragment

    for gene in PCG:
        if gene not in data:
            continue
        partial = read_fasta_dict(DATA / "PCGs_for_alignment" / f"{gene}.fasta")
        data[gene][label(PARTIAL)] = partial[label(PARTIAL)]

    required = set(TAXA)
    for gene, records in data.items():
        if set(records) != required:
            raise ValueError(f"{gene} is missing genes for {sorted(required - set(records))}")
        data[gene] = {taxon: records[taxon] for taxon in TAXA}
    return data


def run(command):
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{' '.join(command)} failed: {result.stderr.strip()}")
    return result.stdout


def align_and_trim(out, genes=GENES):
    mafft_bin, trimal_bin = mafft(), trimal()
    raw_dir, aligned_dir = out / "unaligned", out / "aligned"
    raw_dir.mkdir(parents=True, exist_ok=True)
    aligned_dir.mkdir(parents=True, exist_ok=True)
    mafft_args = [mafft_bin, "--localpair", "--maxiterate", "1000", "--quiet"]
    for gene, records in gene_sequences(genes).items():
        raw = raw_dir / f"{gene}.fasta"
        write_fasta(raw, list(records.items()))
        nt_aln = aligned_dir / f"{gene}_nt_aln.fasta"
        trimmed = aligned_dir / f"{gene}_trim.fasta"
        if gene in PCG:
            aa = aligned_dir / f"{gene}_aa.fasta"
            aa_aln = aligned_dir / f"{gene}_aa_aln.fasta"
            proteins = [(taxon, translate(sequence)) for taxon, sequence in records.items()]
            for taxon, protein in proteins:
                if "*" in protein or len(records[taxon]) % 3:
                    raise ValueError(f"{gene} {taxon} has an internal stop or partial codon")
            write_fasta(aa, proteins)
            aa_aln.write_text(run([*mafft_args, str(aa)]), encoding="utf-8")
            codon_alignment = []
            for taxon, protein in read_fasta(aa_aln):
                sequence = records[taxon]
                codons = (sequence[i:i + 3] for i in range(0, len(sequence), 3))
                codon_alignment.append((taxon, "".join("---" if residue == "-" else next(codons) for residue in protein)))
            write_fasta(nt_aln, codon_alignment)
            mapping = run([trimal_bin, "-in", str(aa_aln), "-out", os.devnull, "-automated1", "-colnumbering"])
            marker, _, columns = mapping.partition("#ColumnsMap")
            keep = [int(index) for index in re.findall(r"\d+", columns)]
            if not keep:
                raise ValueError(f"trimAl did not return a column map for {gene}: {marker.strip()}")
            trim = [(taxon, "".join(seq[3*i:3*i + 3] for i in keep)) for taxon, seq in codon_alignment]
            write_fasta(trimmed, trim)
        else:
            nt_aln.write_text(run([*mafft_args, str(raw)]), encoding="utf-8")
            run([trimal_bin, "-in", str(nt_aln), "-out", str(trimmed), "-automated1"])
    return aligned_dir


def write_matrix(genes, aligned_dir, fasta, partitions):
    alignments = {gene: read_fasta_dict(aligned_dir / f"{gene}_trim.fasta") for gene in genes}
    sequences = {taxon: [] for taxon in TAXA}
    start = 1
    charsets = []
    for gene, records in alignments.items():
        lengths = {len(sequence) for sequence in records.values()}
        expected = set(TAXA)
        if set(records) != expected or len(lengths) != 1 or 0 in lengths:
            raise ValueError(f"{gene}: expected an aligned matrix for the study taxa")
        length = lengths.pop()
        end = start + length - 1
        if gene in PCG:
            if length % 3:
                raise ValueError(f"{gene}: trimmed alignment length must be divisible by three")
            charsets.extend(f"  charset {gene}_pos{offset + 1} = {start + offset}-{end}\\3;" for offset in range(3))
        else:
            charsets.append(f"  charset {gene} = {start}-{end};")
        for taxon in TAXA:
            sequences[taxon].append(records.get(taxon, "-" * length))
        start = end + 1

    write_fasta(fasta, [(taxon, "".join(parts)) for taxon, parts in sequences.items()])
    partitions.write_text("#nexus\nbegin sets;\n" + "\n".join(charsets) + "\nend;\n", encoding="utf-8")
    print(f"{fasta}: {len(sequences)} taxa, {start - 1:,} bp")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=OUT / "phylo_mito")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--from-trimmed", action="store_true",
                       help="concatenate the archived 19-taxon per-gene alignments")
    modes.add_argument("--rebuild-rrna", action="store_true",
                       help="preserve archived PCG alignments and rebuild 12S and 16S including KP728257")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.from_trimmed:
        aligned_dir = DATA / "aligned"
    elif args.rebuild_rrna:
        aligned_dir = align_and_trim(args.out_dir, RRNA)
        for gene in PCG:
            name = f"{gene}_trim.fasta"
            copyfile(DATA / "aligned" / name, aligned_dir / name)
    else:
        aligned_dir = align_and_trim(args.out_dir)

    write_matrix(GENES, aligned_dir, args.out_dir / "PCGs_rRNA_concat.fasta",
                 args.out_dir / "partitions.nex")
    if args.rebuild_rrna:
        for name in ("PCGs_only_concat.fasta", "partitions_PCGs_only.nex"):
            copyfile(DATA / name, args.out_dir / name)
    else:
        write_matrix(PCG, aligned_dir, args.out_dir / "PCGs_only_concat.fasta",
                     args.out_dir / "partitions_PCGs_only.nex")


if __name__ == "__main__":
    main()
