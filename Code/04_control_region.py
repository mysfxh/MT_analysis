#!/usr/bin/env python3
"""Control-region extraction, tandem repeats and pairwise alignment blocks.

Reproduces the data behind Fig. 3:
  * CR sequences of B. jinggangensis, M. sp. HW-2022 and M. sp. FH-2015
  * TRF 4.09 tandem repeats (match 2, mismatch/indel 7, pm/pi 80/10,
    minimum score 50, maximum period 500)
  * pairwise global alignment blocks (>= 40 bp homologous blocks and
    B. jinggangensis segments absent from M. sp. HW-2022)

The three CRs use the intergenic trnPro–trnPhe interval. By default, the
script parses the bundled TRF .dat files for those intervals. Pass ``--run-trf``
to rerun the external program.

Usage:
    python code/04_control_region.py
    python code/04_control_region.py --run-trf
"""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from mito_utils import (
    DATA, OUT, genomes, load_features, trf, write_csv, write_fasta, zppl,
)

FOCAL = ["ZPPL-1", "NC_060625.1", "KT601071.1"]
TRF_PARAMETERS = ["2", "7", "7", "80", "10", "50", "500"]


def control_regions() -> tuple[dict[str, str], list[dict]]:
    """Extract the interval after trnPro and before the next trnPhe."""
    focal_sequence, focal_features = zppl()
    features = load_features()
    sequences = genomes()
    features["ZPPL-1"] = focal_features
    sequences["ZPPL-1"] = focal_sequence
    regions, boundaries = {}, []
    for taxon in FOCAL:
        sequence = sequences[taxon]
        genes = {f[0].lower(): f for f in features[taxon]}
        # Coordinates follow the stored genome, where trnPro is on the reverse strand.
        start = genes["trnpro"][3] % len(sequence) + 1
        end = (genes["trnphe"][2] - 2) % len(sequence) + 1
        region = sequence[start - 1:end] if start <= end else sequence[start - 1:] + sequence[:end]
        regions[taxon] = region
        annotated_start, annotated_end = next(
            ((f[2], f[3]) for f in features[taxon] if f[1] == "D"), (None, None)
        )
        boundaries.append({
            "taxon": taxon, "start": start, "end": end, "length": len(region),
            "annotated_start": annotated_start, "annotated_end": annotated_end,
        })
    return regions, boundaries


def parse_trf_dat(path: Path, taxon: str, sequence: str) -> list[dict]:
    """Parse a TRF .dat table and check the intervals against its input sequence."""
    hits = []
    lines = path.read_text(encoding="utf-8").splitlines()
    if f"Parameters: {' '.join(TRF_PARAMETERS)}" not in lines:
        raise ValueError(f"Unexpected TRF parameters in {path}")
    for line in lines:
        columns = line.split()
        if len(columns) >= 15 and columns[0].isdigit():
            start, end = int(columns[0]), int(columns[1])
            if not 1 <= start <= end <= len(sequence) or columns[14].upper() != sequence[start - 1:end]:
                raise ValueError(f"TRF hit {start}–{end} in {path} does not match the CR sequence")
            hits.append({
                "taxon": taxon,
                "start": start,
                "end": end,
                "period": int(columns[2]),
                "copies": float(columns[3]),
                "consensus_size": int(columns[4]),
                "percent_match": int(columns[5]),
                "percent_indels": int(columns[6]),
                "score": int(columns[7]),
                "consensus": columns[13],
            })
    return hits


def run_trf(regions: dict[str, str]) -> list[dict]:
    executable = trf()
    work = OUT / "trf"
    work.mkdir(exist_ok=True)
    hits = []
    for taxon, sequence in regions.items():
        fasta = work / f"CR_{taxon}.fasta"
        write_fasta(fasta, [(taxon, sequence)])
        subprocess.run(
            [executable, fasta.name, *TRF_PARAMETERS, "-h", "-d"],
            cwd=work, check=True, capture_output=True, text=True,
        )
        dat = work / f"{fasta.name}.{'.'.join(TRF_PARAMETERS)}.dat"
        if not dat.exists():
            raise SystemExit(f"TRF did not produce {dat}")
        hits.extend(parse_trf_dat(dat, taxon, sequence))
    return hits


def nonoverlapping(hits: list[dict]) -> list[dict]:
    """Keep the best-scoring non-overlapping repeat block per taxon."""
    kept = []
    for taxon in FOCAL:
        taxon_hits = sorted((h for h in hits if h["taxon"] == taxon), key=lambda h: -h["score"])
        blocks: list[dict] = []
        for hit in taxon_hits:
            if all(hit["end"] < block["start"] or hit["start"] > block["end"] for block in blocks):
                blocks.append(hit)
        kept.extend(sorted(blocks, key=lambda h: h["start"]))
    return kept


def alignment_blocks(target: str, query: str, reference: str) -> tuple[list[dict], dict]:
    """Global alignment and block decomposition (1-based inclusive coordinates)."""
    from Bio import Align

    aligner = Align.PairwiseAligner(
        mode="global", match_score=2, mismatch_score=-3,
        open_gap_score=-8, extend_gap_score=-0.5,
    )
    alignment = aligner.align(target, query)[0]
    x, y = str(alignment[0]), str(alignment[1])

    blocks: list[dict] = []
    zppl_index = reference_index = 0
    current = None
    z_start = reference_start = column_start = 0
    for column, (a, b) in enumerate(zip(x, y)):
        kind = "ZPPL_only" if b == "-" else ("reference_only" if a == "-" else "paired")
        if kind != current:
            if current is not None:
                blocks.append({
                    "reference": reference, "type": current,
                    "ZPPL_start": z_start + 1, "ZPPL_end": zppl_index,
                    "reference_start": reference_start + 1, "reference_end": reference_index,
                    "alignment_start": column_start + 1, "alignment_end": column, "length": column - column_start,
                })
            current = kind
            z_start, reference_start, column_start = zppl_index, reference_index, column
        zppl_index += a != "-"
        reference_index += b != "-"
    blocks.append({
        "reference": reference, "type": current,
        "ZPPL_start": z_start + 1, "ZPPL_end": zppl_index,
        "reference_start": reference_start + 1, "reference_end": reference_index,
        "alignment_start": column_start + 1, "alignment_end": len(x), "length": len(x) - column_start,
    })

    matches = sum(a == b and a != "-" for a, b in zip(x, y))
    mismatches = sum(a != b and a != "-" and b != "-" for a, b in zip(x, y))
    zppl_only = sum(a != "-" and b == "-" for a, b in zip(x, y))
    reference_only = sum(a == "-" and b != "-" for a, b in zip(x, y))
    summary = {
        "reference": reference,
        "ZPPL_length": len(target),
        "reference_length": len(query),
        "length_delta": len(target) - len(query),
        "identical_bases": matches,
        "mismatches": mismatches,
        "ZPPL_only_bases": zppl_only,
        "reference_only_bases": reference_only,
        "net_insertion_bp": zppl_only - reference_only,
        "paired_identity": matches / (matches + mismatches) if matches + mismatches else None,
        "score": alignment.score,
        "method": "global affine; match 2, mismatch -3, gap open -8, gap extend -0.5",
    }
    return blocks, summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-trf", action="store_true", help="run TRF instead of parsing the bundled .dat files")
    args = parser.parse_args()

    regions, boundaries = control_regions()
    write_fasta(OUT / "CR_sequences.fasta", list(regions.items()))
    write_csv(OUT / "CR_boundaries.csv", boundaries)

    hits = run_trf(regions) if args.run_trf else [
        hit
        for taxon, sequence in regions.items()
        for hit in parse_trf_dat(DATA / "TRF_raw" / f"{taxon}.dat", taxon, sequence)
    ]
    write_csv(OUT / "CR_tandem_repeats.csv", hits, fieldnames=[
        "taxon", "start", "end", "period", "copies", "consensus_size",
        "percent_match", "percent_indels", "score", "consensus",
    ])
    write_csv(OUT / "CR_repeat_blocks.csv", nonoverlapping(hits), fieldnames=[
        "taxon", "start", "end", "period", "copies", "consensus_size",
        "percent_match", "percent_indels", "score", "consensus",
    ])

    all_blocks, summaries = [], []
    for reference in ("NC_060625.1", "KT601071.1"):
        blocks, summary = alignment_blocks(regions["ZPPL-1"], regions[reference], reference)
        all_blocks.extend(blocks)
        summaries.append(summary)
    write_csv(OUT / "CR_alignment_blocks.csv", all_blocks)
    write_csv(OUT / "CR_alignment_summary.csv", summaries)

    print(f"Wrote CR tables to {OUT}")
    for summary in summaries:
        print(f"  ZPPL-1 vs {summary['reference']}: "
              f"{summary['ZPPL_length']} / {summary['reference_length']} bp, "
              f"{summary['ZPPL_only_bases']} ZPPL-only and {summary['reference_only_bases']} reference-only bases")
    print(f"  TRF hits: {len(hits)} ({'recomputed' if args.run_trf else 'archived TRF .dat files'})")


if __name__ == "__main__":
    main()
