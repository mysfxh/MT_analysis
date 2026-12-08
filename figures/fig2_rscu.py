"""Fig. 2: relative synonymous codon usage (RSCU) of the 13 PCGs of B. jinggangensis (this study).
Input: results/Fig2_RSCU.csv (codon counts; stop codons excluded).
RSCU = observed count x number of synonymous codons / total count of the codon family.
Leu and Ser are split into their tRNA families: Leu1 = CUN, Leu2 = UUR, Ser1 = AGY, Ser2 = UCN."""
import csv
from collections import defaultdict
from matplotlib.patches import Rectangle
from nstyle import *

AA3 = {"A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly", "H": "His", "I": "Ile", "K": "Lys",
       "L": "Leu", "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val",
       "W": "Trp", "Y": "Tyr"}
COLS = [BLUE, ORANGE, GREEN, PURPLE]
TXT = ["white", INK, "white", INK]


def family(aa, codon):
    if aa == "L": return "Leu1" if codon.startswith("CT") else "Leu2"
    if aa == "S": return "Ser1" if codon.startswith("AG") else "Ser2"
    return AA3[aa]


def main():
    src = DATA / "Fig2_RSCU.csv"
    fam = defaultdict(list)
    for r in csv.DictReader(open(src, encoding="utf-8-sig")):
        fam[family(r["AminoAcid"], r["Codon"])].append((r["Codon"].replace("T", "U"), int(r["Count"])))
    total = sum(n for v in fam.values() for _, n in v)
    order = sorted(fam, key=lambda f: -sum(n for _, n in fam[f]))

    fig = plt.figure(figsize=(DOUBLE, 72 * MM))
    ax = fig.add_axes([0.055, 0.385, 0.94, 0.595])
    tl = fig.add_axes([0.055, 0.0, 0.94, 0.355], sharex=ax)
    w = 0.72
    for i, f in enumerate(order):
        cod = sorted(fam[f]); k = len(cod); tot = sum(n for _, n in cod)
        bottom = 0.0
        for j, (c, n) in enumerate(cod):
            v = n * k / tot
            ax.bar(i, v, bottom=bottom, width=w, color=COLS[j], edgecolor="white", linewidth=0.4)
            bottom += v
            tl.add_patch(Rectangle((i - w / 2, -j - 0.92), w, 0.84, facecolor=COLS[j], edgecolor="none"))
            tl.text(i, -j - 0.5, c, ha="center", va="center", fontsize=5, color=TXT[j], family=MONO)
        ax.text(i, bottom + 0.06, f"{100 * tot / total:.1f}", ha="center", va="bottom", fontsize=5, color=MUTED)
        tl.text(i, 0.42, f, ha="center", va="center", fontsize=6)
    ax.set_ylim(0, 4.45); ax.set_yticks(range(5))
    ax.set_ylabel("RSCU")
    ax.set_xlim(-0.55, len(order) - 0.45)
    ax.tick_params(axis="x", length=0, labelbottom=False)
    ax.spines["bottom"].set_visible(False)
    ax.axhline(0, color=INK, lw=0.5)
    tl.set_ylim(-4.05, 0.85); tl.axis("off")
    save(fig, "Fig2_RSCU")


if __name__ == "__main__":
    main()
