"""Fig. S3: tRNAscan-SE structures drawn with archived ViennaRNA 2.7.2 coordinates."""
import csv
from collections import defaultdict

import numpy as np
from matplotlib.lines import Line2D

from nstyle import BLUE, DOUBLE, GREEN, INK, MUTED, ORANGE, ROOT, plt, save

DATA = ROOT / "data"
WC_PAIRS = {"AU", "UA", "GC", "CG"}
GU_PAIRS = {"GU", "UG"}
PAIR_COLORS = {**dict.fromkeys(WC_PAIRS, BLUE), **dict.fromkeys(GU_PAIRS, ORANGE)}


def read_structure(path):
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    return [(name[1:], seq, db) for name, seq, db in zip(lines[::3], lines[1::3], lines[2::3])]


def read_viennarna_coordinates(path):
    records = defaultdict(list)
    with path.open(encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            records[row["gene"]].append((
                int(row["position"]), row["base"], float(row["x"]), float(row["y"]), row["anticodon"] == "True",
            ))
    return {gene: sorted(rows) for gene, rows in records.items()}


def pairs(dot_bracket):
    left = []
    for index, symbol in enumerate(dot_bracket):
        if symbol == "(":
            left.append(index)
        elif symbol == ")":
            yield left.pop(), index


def main():
    structures = read_structure(DATA / "trna_structures.dbn")
    coordinates = read_viennarna_coordinates(DATA / "trna_viennarna_coordinates.csv")
    nrows, ncols = 5, 5
    fig, axes = plt.subplots(nrows, ncols, figsize=(DOUBLE, DOUBLE * 1.08))
    fig.subplots_adjust(left=0.014, right=0.986, bottom=0.012, top=0.984, wspace=0.09, hspace=0.30)
    for ax in axes.flat:
        ax.axis("off")
    for ax, (gene, seq, structure) in zip(axes.flat, structures):
        rows = coordinates[gene]
        observed_seq = "".join(base for _, base, *_ in rows)
        if observed_seq != seq or len(seq) != len(structure) or [row[0] for row in rows] != list(range(1, len(seq) + 1)):
            raise ValueError(f"ViennaRNA coordinates do not match the structure for {gene}")
        anticodon = "".join(base for _, base, _, _, is_anticodon in rows if is_anticodon)
        coords = np.array([(x, y) for _, _, x, y, _ in rows])
        ax.plot(coords[:, 0], coords[:, 1], color="#BFC6CA", linewidth=0.5, zorder=1)
        for i, j in pairs(structure):
            kind = seq[i] + seq[j]
            color = PAIR_COLORS.get(kind, MUTED)
            ax.plot(coords[[i, j], 0], coords[[i, j], 1], color=color, linewidth=0.85,
                    linestyle="-" if kind in PAIR_COLORS else ":", zorder=2)
        for _, base, x, y, is_anticodon in rows:
            ax.text(x, y, base, ha="center", va="center", fontsize=4.6,
                    color=GREEN if is_anticodon else INK, fontweight="bold" if is_anticodon else "normal",
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.06}, zorder=3)
        for endpoint, label, offset in ((coords[0], "5′", (-3, 4)), (coords[-1], "3′", (3, 4))):
            ax.annotate(label, endpoint, xytext=offset, textcoords="offset points",
                        fontsize=4.3, color=MUTED, ha="right" if offset[0] < 0 else "left", va="bottom")
        ax.text(0.02, 1.08, gene, transform=ax.transAxes, fontsize=6, fontweight="bold", va="bottom")
        ax.text(0.02, 1.00, f"{anticodon}, {len(seq)} nt", transform=ax.transAxes, fontsize=5, color=MUTED, va="bottom")
        ax.set_aspect("equal")
        ax.margins(x=0.10, y=0.12)

    legend = [
        Line2D([0], [0], color=BLUE, lw=0.9, label="Watson–Crick pair"),
        Line2D([0], [0], color=ORANGE, lw=0.9, label="G–U pair"),
        Line2D([0], [0], marker="$GAA$", color=GREEN, markersize=12, linewidth=0, label="Anticodon"),
    ]
    axes[-1, 3].legend(handles=legend, loc="center", fontsize=6, labelspacing=0.9)
    save(fig, "FigS3_tRNA_structures")


if __name__ == "__main__":
    main()
