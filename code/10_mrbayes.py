"""Prepare, run or summarize the 13-PCG + 2-rRNA MrBayes analysis."""
import argparse
import os
import re
import shutil
import subprocess
from pathlib import Path

from mito_utils import DATA, OUT, find_program, read_fasta

OUTGROUP = "Pelobates_cultripes_NC_008144"
DEFAULT_GENERATIONS = 10_000_000
SAMPLE_FREQUENCY = 1_000
BURN_IN = 0.25


def write(out, fasta, scheme, generations, sample_frequency=SAMPLE_FREQUENCY):
    records = read_fasta(fasta)
    lengths = {len(sequence) for _, sequence in records}
    if not records or len(lengths) != 1 or 0 in lengths:
        raise ValueError("Expected equal-length sequences in the input FASTA")
    length = lengths.pop()
    ranges = re.findall(r"charset\s+\S+\s*=\s*([^;]+);", scheme.read_text(), re.IGNORECASE)
    positions = []
    for block in ranges:
        for region in block.replace(",", " ").split():
            match = re.fullmatch(r"(\d+)-(\d+)(?:\\(\d+))?", region)
            if not match:
                raise ValueError(f"Unsupported partition range: {region}")
            start, end, step = match.groups()
            positions.extend(range(int(start), int(end) + 1, int(step or "1")))
    if sorted(positions) != list(range(1, length + 1)):
        raise ValueError("ModelFinder partitions must cover each matrix column once")

    data = [
        "#NEXUS", "begin data;", f" dimensions ntax={len(records)} nchar={length};",
        " format datatype=dna missing=? gap=-;", " matrix",
    ]
    data += [f"  {taxon} {seq}" for taxon, seq in records] + [" ;", "end;", ""]
    (out / "BI_data_only.nex").write_text("\n".join(data) + "\n")

    names = [f"p{i + 1}" for i in range(len(ranges))]
    commands = [
        "begin mrbayes;",
        " set autoclose=yes nowarn=yes seed=1148779228 swapseed=1792071111;",
        *[f" charset {name} = {interval.strip()};" for name, interval in zip(names, ranges)],
        f" partition best = {len(names)}: {', '.join(names)};",
        " set partition=best;",
        " lset applyto=(all) nst=6 rates=invgamma;",
        " unlink statefreq=(all) revmat=(all) shape=(all) pinvar=(all);",
        " prset applyto=(all) ratepr=variable;",
        f" outgroup {OUTGROUP};",
        f" mcmc ngen={generations} samplefreq={sample_frequency} printfreq=10000 nruns=2 nchains=4 diagnfreq=10000 stoprule=no;",
        "end;",
    ]
    (out / "BI_mito.nex").write_text("\n".join(data + commands) + "\n")
    print(f"{out / 'BI_mito.nex'}: {len(names)} partitions")


def run(out):
    if any(out.glob("BI_mito.nex.run*.?")):
        raise FileExistsError(f"Run files already exist in {out}. Choose an empty output directory for another run.")
    command = [find_program("mb", "mrbayes"), "BI_mito.nex"]
    with (out / "BI_mito.log").open("w") as handle:
        subprocess.run(command, cwd=out, stdout=handle, stderr=subprocess.STDOUT, check=True)


def summarize(out):
    for run_number in (1, 2):
        shutil.copyfile(out / f"BI_mito.nex.run{run_number}.p", out / f"BI_final.run{run_number}.p")
        trees = (out / f"BI_mito.nex.run{run_number}.t").read_text().rstrip()
        if not re.search(r"\bend;\s*$", trees, re.IGNORECASE):
            if not trees.endswith(";"):
                trees = trees[:trees.rindex(";") + 1]
            trees += "\nend;"
        (out / f"BI_final.run{run_number}.t").write_text(trees + "\n")
    summarizer = [
        "#NEXUS", "begin mrbayes;", " set autoclose=yes nowarn=yes;", " execute BI_data_only.nex;",
        f" outgroup {OUTGROUP};", f" sump filename=BI_final relburnin=yes burninfrac={BURN_IN};",
        f" sumt filename=BI_final relburnin=yes burninfrac={BURN_IN} conformat=figtree outputname=BI_mito_final;",
        "end;",
    ]
    (out / "sumt_final.nex").write_text("\n".join(summarizer) + "\n")
    command = [find_program("mb", "mrbayes"), "sumt_final.nex"]
    log = out / "sumt_final.log"
    with log.open("w") as handle:
        subprocess.run(command, cwd=out, stdout=handle, stderr=subprocess.STDOUT, check=True)
    if not (out / "BI_mito_final.con.tre").is_file():
        raise RuntimeError(f"MrBayes did not write a consensus tree. See {log}")
    for line in log.read_text().splitlines():
        if re.search(r"Average standard deviation|Maximum standard deviation|Summaries are based", line):
            print(line.strip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["write", "run", "summarize"])
    parser.add_argument("--out-dir", type=Path, default=OUT / "phylo_mito")
    parser.add_argument("--matrix", type=Path, default=DATA / "PCGs_rRNA_concat.fasta")
    parser.add_argument("--scheme", type=Path, default=DATA / "ML_mito.best_scheme.nex")
    parser.add_argument("--generations", type=int, default=int(os.getenv("NGEN", DEFAULT_GENERATIONS)))
    parser.add_argument("--sample-frequency", type=int, default=int(os.getenv("SAMPLE_FREQ", SAMPLE_FREQUENCY)))
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.action == "write":
        if args.sample_frequency <= 0:
            parser.error("--sample-frequency must be positive")
        if args.generations < args.sample_frequency or args.generations % args.sample_frequency:
            parser.error("--generations must be a positive multiple of --sample-frequency")
        write(args.out_dir, args.matrix, args.scheme, args.generations, args.sample_frequency)
    elif args.action == "run":
        run(args.out_dir)
    else:
        summarize(args.out_dir)


if __name__ == "__main__":
    main()
