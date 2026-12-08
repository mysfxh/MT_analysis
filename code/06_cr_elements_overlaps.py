#!/usr/bin/env python3
"""Scan control-region elements and compare ATP8/ATP6 and ND4L/ND4 overlaps.

The five queries are searched on the forward strand of 14 Megophryinae
mitogenomes with complete control regions (excluding partial genome KP728257.1
and M. carinense PZ542250.1, whose trnPro–trnPhe interval is only 44 bp),
allowing up to four substitutions. Fig. S4 uses distinct hits from each
trnPro–trnPhe interval. Gene overlaps (Fig. 4) are measured from the annotated
CDS coordinates across 15 Megophryinae mitogenomes (excluding only KP728257.1).

Usage:
    python code/06_cr_elements_overlaps.py
"""
from __future__ import annotations

import json

from mito_utils import ACC, INGROUP, OUT, genomes, load_features, write_csv, zppl

ELEMENTS = {
    "central motif": "TAGATGGCCCATGACAACCCTAACTGTGTTCA",
    "OH-like": "GGGGGGTCCTTTCACC",
    "CSB-1-like": "GAATGCTCGATAGACAT",
    "CSB-2": "CCCCCCCTACCCCCCC",
    "CSB-3-like": "GCAATTGCCCAAGCATAGACAC",
}
FOCAL = "ZPPL-1"
JUNCTIONS = (("ATP8", "ATP6"), ("ND4L", "ND4"))
CONTEXT_BP = 12
CR_EXCLUDED = {"KP728257.1", "PZ542250.1"}


def scan_motif(seq: str, motif: str, max_mismatches: int = 4) -> list[tuple[int, int, str]]:
    """Find all forward matches on the circular genome, ordered by mismatches and position."""
    length = len(motif)
    circular = seq + seq[:length - 1]
    candidates = []
    for i in range(len(seq)):
        window = circular[i:i + length]
        mismatches = sum(a != b for a, b in zip(window, motif))
        if mismatches <= max_mismatches:
            candidates.append((mismatches, i + 1, window))
    return sorted(candidates)


def attribute_copies(candidates: list[dict], length: int) -> list[dict]:
    """Select distinct in-CR copies, taking the better match in overlapping windows."""
    hits = []
    for candidate in candidates:
        start = candidate["CR_start"]
        if all(abs(start - hit["CR_start"]) >= length for hit in hits):
            hits.append(candidate)
    return hits


def main() -> None:
    sequences = genomes()
    features = load_features()
    sequences[FOCAL], features[FOCAL] = zppl()
    order = [FOCAL] + [acc for acc in INGROUP if acc != "KP728257.1"]
    element_order = [FOCAL] + [acc for acc in INGROUP if acc not in CR_EXCLUDED]
    names = {acc: ACC[acc] for acc in order if acc != FOCAL}
    names[FOCAL] = "B. jinggangensis (this study)"

    scan_rows = []
    element_rows = []
    overlap_rows = []
    elem = {name: {} for name in ELEMENTS}
    junc = {"/".join(pair): {} for pair in JUNCTIONS}
    for taxon in order:
        seq = sequences[taxon]
        genes = {feature[0].lower(): feature for feature in features[taxon]}
        accession = "" if taxon == FOCAL else taxon
        name = names[taxon]
        if taxon in element_order:
            genome_start = genes["trnpro"][3] % len(seq) + 1
            genome_end = (genes["trnphe"][2] - 2) % len(seq) + 1
            cr_length = (genome_end - genome_start) % len(seq) + 1
            for element, motif in ELEMENTS.items():
                candidates = []
                motif_length = len(motif)
                genome_matches = scan_motif(seq, motif)
                for mismatches, start, window in genome_matches:
                    cr_start = (start - genome_start) % len(seq) + 1
                    cr_end = cr_start + motif_length - 1
                    within_cr = cr_end <= cr_length
                    candidates.append({
                        "taxon": name, "accession": accession, "element": element,
                        "genome_start": start, "genome_end": (start + motif_length - 2) % len(seq) + 1,
                        "genome_length": len(seq), "sequence": window, "mismatches": mismatches,
                        "within_CR": within_cr, "CR_start": cr_start if within_cr else None,
                        "CR_end": cr_end if within_cr else None,
                        "best_genome": mismatches == genome_matches[0][0],
                    })
                hits = attribute_copies([row for row in candidates if row["within_CR"]], motif_length)
                best_cr = hits[0]["mismatches"] if hits else None
                attributed_starts = {row["genome_start"] for row in hits}
                for row in candidates:
                    attributed = row["genome_start"] in attributed_starts
                    row["attributed_CR_copy"] = attributed
                    row["same_best_CR_copy"] = attributed and row["mismatches"] == best_cr
                    row["other_CR_copy"] = attributed and row["mismatches"] != best_cr
                scan_rows.extend(candidates)
                elem[element][taxon] = [
                    {"start": row["CR_start"], "end": row["CR_end"],
                     "mismatches": row["mismatches"], "sequence": row["sequence"],
                     "same_best": row["same_best_CR_copy"]}
                    for row in hits
                ]
                element_rows.append({
                    "taxon": name, "accession": accession, "element": element,
                    "hits": len(hits), "mismatches": best_cr,
                    "same_best_hits": sum(row["same_best_CR_copy"] for row in hits),
                    "other_CR_copies": sum(row["other_CR_copy"] for row in hits),
                    "CR_positions_1based": ";".join(str(row["CR_start"]) for row in hits),
                    "genome_positions_1based": ";".join(str(row["genome_start"]) for row in hits),
                    "mismatch_counts": ";".join(str(row["mismatches"]) for row in hits),
                    "sequences": ";".join(row["sequence"] for row in hits),
                })

        for upstream, downstream in JUNCTIONS:
            junction = f"{upstream}/{downstream}"
            upstream_end = genes[upstream.lower()][3]
            downstream_start = genes[downstream.lower()][2]
            overlap = max(0, upstream_end - downstream_start + 1)
            overlap_seq = seq[downstream_start - 1:upstream_end] if overlap else ""
            context = seq[downstream_start - 1 - CONTEXT_BP:upstream_end + CONTEXT_BP]
            overlap_rows.append({
                "taxon": name, "accession": accession, "junction": junction,
                "upstream_end": upstream_end, "downstream_start": downstream_start,
                "overlap_bp": overlap, "overlap_seq": overlap_seq, "context": context,
            })
            junc[junction][taxon] = (overlap_seq, context)

    write_csv(OUT / "CR_motif_scan_hits.csv", scan_rows)
    write_csv(OUT / "FigS4_CR_elements.csv", element_rows)
    write_csv(OUT / "Fig4_overlap_junctions.csv", overlap_rows)
    payload = {"order": order, "element_order": element_order, "labels": names, "elem": elem, "junc": junc}
    (OUT / "motifs.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote CR-element ({len(element_order)} mitogenomes) and junction ({len(order)} mitogenomes) tables to {OUT}")


if __name__ == "__main__":
    main()
