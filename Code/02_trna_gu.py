#!/usr/bin/env python3
"""G-U pairs in the 22 tRNAs, counted separately for each structural arm.

Reproduces Table S2. Structures come from tRNAscan-SE 2.0.12 (vertebrate
mitochondrial model); the dot-bracket strings in ``data/trna_structures.dbn``
are the input. The acceptor, DHU, anticodon and TPsiC arms are identified from
the pairing pattern, as in Zhao et al. (2024).

Usage:
    python code/02_trna_gu.py
"""
from __future__ import annotations

from mito_utils import DATA, OUT, read_csv, write_csv

ARMS = ("acceptor", "DHU", "anticodon", "TPsiC")


def read_dbn(path):
    """Read a three-line-per-record DBN file."""
    records = []
    for block in open(path, encoding="utf-8").read().split(">"):
        lines = [line.strip() for line in block.splitlines() if line.strip()]
        if len(lines) >= 3:
            records.append((lines[0], lines[1], lines[2].split()[0]))
    return records


def pair_map(structure: str) -> dict[int, int]:
    """Return the dot-bracket pairing map (0-based, only canonical brackets)."""
    stack, pairs = [], {}
    for i, char in enumerate(structure):
        if char == "(":
            stack.append(i)
        elif char == ")":
            j = stack.pop()
            pairs[j] = i
    return pairs


def arm_helices(pairs: dict[int, int]) -> dict[str, list[tuple[int, int]]]:
    """Assign each base pair to the acceptor, DHU, anticodon or TPsiC helix."""
    # The acceptor stem is the outermost stacked run.
    i0 = min(pairs)
    acceptor = [(i0, pairs[i0])]
    a, b = i0, pairs[i0]
    while a + 1 in pairs and pairs[a + 1] == b - 1:
        a, b = a + 1, b - 1
        acceptor.append((a, b))

    def top_branches(left: int, right: int):
        branches, k = [], left + 1
        while k < right:
            if k in pairs:
                branches.append([(i, j) for i, j in pairs.items() if k <= i <= pairs[k]])
                k = pairs[k] + 1
            else:
                k += 1
        return branches

    branches = top_branches(a, b)
    # A bulge or mismatch can interrupt the acceptor; extend through the next run.
    while len(branches) == 1:
        a, b = min(branches[0])
        acceptor.append((a, b))
        while a + 1 in pairs and pairs[a + 1] == b - 1:
            a, b = a + 1, b - 1
            acceptor.append((a, b))
        branches = top_branches(a, b)

    return {"acceptor": acceptor, "_branches": branches}


def classify(seq: str, structure: str, anticodon: str) -> dict:
    pairs = pair_map(structure)
    helices = arm_helices(pairs)
    branches = helices.pop("_branches")

    def loop(helix):
        inner = max(helix)
        return seq[inner[0] + 1:inner[1]]

    if len(branches) >= 3:
        anticodon_index = 1
    else:
        anticodon_index = next(
            (n for n, helix in enumerate(branches) if anticodon in loop(helix)), 0
        )

    arms = {"acceptor": helices["acceptor"]}
    for n, helix in enumerate(branches):
        if n == anticodon_index:
            arms["anticodon"] = helix
        elif n < anticodon_index:
            arms["DHU"] = helix
        elif n == len(branches) - 1:
            arms["TPsiC"] = helix
        else:
            arms["variable"] = helix

    result = {}
    for arm in ARMS:
        helix = arms.get(arm)
        if helix is None:
            result[f"{arm}_bp"] = 0
            result[f"{arm}_GU"] = None
            continue
        result[f"{arm}_bp"] = len(helix)
        result[f"{arm}_GU"] = sum(
            1 for i, j in helix if {seq[i], seq[j]} == {"G", "U"}
        )
    result["total_GU"] = sum(
        value for key, value in result.items() if key.endswith("_GU") and value is not None
    )
    result["DHU_arm_present"] = "DHU" in arms
    return result


def main() -> None:
    qc = {row["gene"]: row for row in read_csv(DATA / "trna_qc.csv")}
    rows = []
    for name, seq, structure in read_dbn(DATA / "trna_structures.dbn"):
        anticodon = qc[name]["anticodon"].replace("T", "U")
        counts = classify(seq, structure, anticodon)
        dhu_present = counts.pop("DHU_arm_present")
        rows.append({
            "tRNA": name,
            "anticodon": anticodon,
            "length": len(seq),
            **counts,
            "other_mismatches": int(qc[name]["noncanonical_pairs"]),
            "note": "" if dhu_present else "DHU arm absent (replaced by a loop)",
        })

    # Table S2 lists the tRNAs with at least one wobble pair.
    wobble_rows = [row for row in rows if row["total_GU"]]
    write_csv(OUT / "TableS2_tRNA_GU_by_arm.csv", wobble_rows, fieldnames=[
        "tRNA", "anticodon", "length",
        "acceptor_bp", "acceptor_GU", "DHU_bp", "DHU_GU",
        "anticodon_bp", "anticodon_GU", "TPsiC_bp", "TPsiC_GU",
        "total_GU", "other_mismatches", "note",
    ])

    totals = {arm: sum(row[f"{arm}_GU"] or 0 for row in rows) for arm in ARMS}
    print(f"Wrote {OUT / 'TableS2_tRNA_GU_by_arm.csv'}")
    print(f"  G-U totals: {totals}; overall {sum(totals.values())}")
    print(f"  tRNAs without G-U: {sum(1 for row in rows if row['total_GU'] == 0)}")


if __name__ == "__main__":
    main()
