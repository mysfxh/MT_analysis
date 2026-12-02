"""Append 22 tRNA alignments to the 13-PCG + 2-rRNA matrix."""
import argparse
import collections
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from mito_utils import (
    DATA, INGROUP, OUT, OUTGROUP3, extract, find_program, genomes, label, mafft,
    read_fasta, read_fasta_dict, reverse_complement, write_fasta, zppl,
)

AA3 = dict(zip(
    ("Phe", "Val", "Leu", "Ile", "Gln", "Met", "Trp", "Ala", "Asn", "Cys",
     "Tyr", "Ser", "Asp", "Lys", "Gly", "Arg", "His", "Glu", "Thr", "Pro"),
    "FVLIQMWANCYSDKGRHETP",
))
ORDER = [
    "trnF", "trnV", "trnL2", "trnI", "trnQ", "trnM", "trnW", "trnA", "trnN", "trnC", "trnY",
    "trnS2", "trnD", "trnK", "trnG", "trnR", "trnH", "trnS1", "trnL1", "trnE", "trnT", "trnP",
]
PARTIAL = "KP728257.1"
ARAGORN_RECORD = re.compile(r"mtRNA-(\w+)\s+(c?)\[(\d+),(\d+)\]\s+(\S+)\s+\((\w+)\)")


def gene_key(amino_acid, anticodon):
    key = "trn" + AA3[amino_acid]
    if amino_acid == "Leu":
        return key + ("1" if anticodon.upper() == "TAG" else "2")
    if amino_acid == "Ser":
        return key + ("1" if anticodon.upper() == "GCT" else "2")
    return key


def run(command):
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{' '.join(command)} failed: {result.stderr.strip()}")
    return result.stdout


def extract_trnas(reference_fasta, genome_fasta, genome, aragorn, blastn):
    length = len(genome)
    write_fasta(genome_fasta, [("genome", genome + genome[:200])])
    candidates = collections.defaultdict(list)
    predictions = run([aragorn, "-mt", "-gcvert", "-c", "-w", str(genome_fasta)])
    for amino_acid, complement, start, end, score, anticodon in ARAGORN_RECORD.findall(predictions):
        start, end = int(start), int(end)
        if amino_acid in AA3 and start <= length:
            strand = "-" if complement else "+"
            candidates[gene_key(amino_acid, anticodon)].append((start, end, strand, float(score)))

    blast = run([
        blastn, "-query", str(reference_fasta), "-subject", str(genome_fasta), "-task", "blastn",
        "-word_size", "7", "-evalue", "1e-2", "-outfmt", "6 qseqid sstart send bitscore qstart qend qlen",
    ])
    best_hits = {}
    for line in blast.splitlines():
        query, start, end, score, query_start, query_end, query_length = line.split("\t")
        score = float(score)
        if query not in best_hits or score > best_hits[query][2]:
            best_hits[query] = (int(start), int(end), score, int(query_start), int(query_end), int(query_length))

    for gene in ORDER:
        hit = best_hits.get(gene)
        predictions = candidates[gene]
        if predictions:
            overlapping = []
            if hit:
                left, right = sorted(hit[:2])
                overlapping = [candidate for candidate in predictions if min(candidate[1], right) - max(candidate[0], left) > 0]
            start, end, strand, _ = max(overlapping or predictions, key=lambda candidate: candidate[3])
            if overlapping:
                method = "ARAGORN (anticodon + BLASTN)"
            else:
                method = "ARAGORN (anticodon)" if len(predictions) == 1 else "ARAGORN (anticodon, best score)"
        elif hit:
            start, end, _, query_start, query_end, query_length = hit
            if start < end:
                start, end, strand = start - (query_start - 1), end + (query_length - query_end), "+"
            else:
                start, end, strand = end - (query_length - query_end), start + (query_start - 1), "-"
            method = "BLASTN hit"
        else:
            yield gene, None, "not found (coded as missing)", ""
            continue

        if start < 1:
            start, end = start + length, end + length
        fragment = (genome + genome)[start - 1:end]
        sequence = reverse_complement(fragment) if strand == "-" else fragment
        yield gene, sequence, method, f"{start}-{end}{'-' if strand == '-' else ''}"


def align_trnas(out):
    import pytrimal

    aragorn, blastn, mafft_bin = find_program("aragorn"), find_program("blastn"), mafft()
    aligned_dir = out / "tRNA"
    aligned_dir.mkdir(exist_ok=True)
    focal, features = zppl()
    reference = {
        gene_key(name[3:6], anticodon): extract(focal, start, end, strand)
        for name, kind, start, end, strand, anticodon in features if kind == "t"
    }
    if set(reference) != set(ORDER):
        raise ValueError("Expected 22 identifiable tRNAs in the focal annotation")
    reference_fasta = out / "ref_tRNA.fa"
    write_fasta(reference_fasta, [(gene, reference[gene]) for gene in ORDER])
    sequences = {gene: {"ZPPL-1": reference[gene]} for gene in ORDER}
    source_rows = []
    genome_data = genomes()
    with TemporaryDirectory(prefix="trna_") as temporary:
        genome_fasta = Path(temporary) / "genome.fa"
        for accession in INGROUP + OUTGROUP3:
            taxon = label(accession)
            if accession == PARTIAL:
                source_rows.append((taxon, "all", "missing (no local genome)", ""))
                continue
            for gene, sequence, method, position in extract_trnas(reference_fasta, genome_fasta, genome_data[accession], aragorn, blastn):
                if sequence is not None:
                    sequences[gene][taxon] = sequence
                source_rows.append((taxon, gene, method, position))

    for gene in ORDER:
        raw, aligned = aligned_dir / f"{gene}_raw.fa", aligned_dir / f"{gene}_aln.fa"
        write_fasta(raw, list(sequences[gene].items()))
        aligned.write_text(run([mafft_bin, "--localpair", "--maxiterate", "1000", "--quiet", str(raw)]), encoding="utf-8")
        records = read_fasta(aligned)
        names, sequences_nt = zip(*records)
        alignment = pytrimal.Alignment([name.encode() for name in names], [seq.encode() for seq in sequences_nt])
        trimmed = pytrimal.AutomaticTrimmer("automated1").trim(alignment)
        write_fasta(aligned_dir / f"{gene}_trim.fa", [(name.decode(), seq.upper()) for name, seq in zip(trimmed.names, trimmed.sequences)])

    (out / "tRNA_sources.tsv").write_text(
        "taxon\ttRNA\tsource\tposition\n" + "".join("\t".join(row) + "\n" for row in source_rows), encoding="utf-8"
    )
    return aligned_dir


def concatenate(base_dir, aligned_dir, out):
    base = read_fasta_dict(base_dir / "PCGs_rRNA_concat.fasta")
    lengths = {len(seq) for seq in base.values()}
    if not base or len(lengths) != 1 or 0 in lengths:
        raise ValueError("The 13-PCG + 2-rRNA matrix must contain equal-length sequences")
    base_length = lengths.pop()
    end = base_length
    partitions = re.sub(r"(?i)\bend;\s*$", "", (base_dir / "partitions.nex").read_text()).rstrip().splitlines()
    matrix = {taxon: [sequence] for taxon, sequence in base.items()}
    for gene in ORDER:
        alignment = read_fasta_dict(aligned_dir / f"{gene}_trim.fa")
        lengths = {len(sequence) for sequence in alignment.values()}
        if len(lengths) != 1 or 0 in lengths or set(alignment) - set(base):
            raise ValueError(f"{gene}: invalid tRNA alignment for the study taxa")
        length = lengths.pop()
        for taxon in base:
            matrix[taxon].append(alignment.get(taxon, "-" * length))
        partitions.append(f"  charset {gene} = {end + 1}-{end + length};")
        end += length
    write_fasta(out / "mito37_concat.fasta", [(taxon, "".join(seqs)) for taxon, seqs in matrix.items()])
    (out / "mito37_partitions.nex").write_text("\n".join(partitions + ["end;", ""]), encoding="utf-8")
    print(f"{out / 'mito37_concat.fasta'}: {len(matrix)} taxa, {end:,} bp ({end - base_length:,} tRNA bp)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out_dir", nargs="?", type=Path, default=OUT / "phylo_mito37")
    parser.add_argument("--base-dir", type=Path, default=DATA, help="directory containing the 13-PCG + 2-rRNA FASTA and partitions")
    parser.add_argument("--from-trimmed", action="store_true", help="concatenate the archived tRNA alignments")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.from_trimmed:
        aligned_dir = DATA / "tRNA_alignments"
        shutil.copyfile(DATA / "tRNA_sources.tsv", args.out_dir / "tRNA_sources.tsv")
    else:
        aligned_dir = align_trnas(args.out_dir)
    concatenate(args.base_dir, aligned_dir, args.out_dir)


if __name__ == "__main__":
    main()
