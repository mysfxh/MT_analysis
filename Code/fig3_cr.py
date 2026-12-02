"""Fig. 3: trnPro–trnPhe control regions of the three focal mitogenomes."""
import csv
import json
from matplotlib.patches import Patch, Polygon, Rectangle
from matplotlib.lines import Line2D
from nstyle import *

Y = {"NC_060625.1": 2.0, "ZPPL-1": 1.0, "KT601071.1": 0.0}
ELEM = {"central motif": PURPLE, "OH-like": VERMIL, "CSB-1-like": GREEN, "CSB-2": ORANGE, "CSB-3-like": BLACK}
Z5, Z3, BAR, RIB = SKY, BLUE, "#EDEDED", "#D0D0D0"


def main():
    with (DATA / "CR_boundaries.csv").open(encoding="utf-8") as handle:
        lengths = {r["taxon"]: int(r["length"]) for r in csv.DictReader(handle)}
    motifs = json.loads((DATA / "motifs.json").read_text(encoding="utf-8"))["elem"]
    elems = {
        taxon: [(name, hit["start"], hit["end"]) for name in ELEM for hit in motifs[name][taxon]]
        for taxon in Y
    }
    left = {taxon: min(hit["start"] for hit in motifs["central motif"][taxon]) for taxon in Y}
    right = {taxon: max(hit["end"] for hit in motifs["CSB-3-like"][taxon]) for taxon in Y}
    zones = {k: {"5": [], "3": []} for k in Y}
    with (DATA / "CR_tandem_repeats.csv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            taxon = row["taxon"]
            start, end = int(row["start"]), int(row["end"])
            if end < left[taxon]:
                zones[taxon]["5"].append((start, end))
            elif start > right[taxon]:
                zones[taxon]["3"].append((start, end))
    zones = {
        taxon: {side: (min(a for a, _ in hits), max(b for _, b in hits)) for side, hits in arrays.items() if hits}
        for taxon, arrays in zones.items()
    }
    blocks = {"NC_060625.1": [], "KT601071.1": []}
    with (DATA / "CR_alignment_blocks.csv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            blocks[row["reference"]].append(row)

    fig = plt.figure(figsize=(DOUBLE, 64 * MM))
    ax = fig.add_axes([0.205, 0.30, 0.785, 0.68])
    h = 0.30
    for ref, rows in blocks.items():
        for r in rows:
            if r["type"] != "paired" or int(r["length"]) < 40: continue
            zs, ze, rs, re_ = int(r["ZPPL_start"]), int(r["ZPPL_end"]), int(r["reference_start"]), int(r["reference_end"])
            y0, y1 = (1 + h / 2, 2 - h / 2) if ref == "NC_060625.1" else (1 - h / 2, 0 + h / 2)
            ax.add_patch(Polygon([(zs, y0), (ze, y0), (re_, y1), (rs, y1)], closed=True, facecolor=RIB,
                                 edgecolor="none", alpha=0.75, zorder=1))
    for k, yy in Y.items():
        ax.add_patch(Rectangle((1, yy - h / 2), lengths[k], h, facecolor=BAR, edgecolor="#7F7F7F", lw=0.4, zorder=2))
        for z, c in (("5", Z5), ("3", Z3)):
            if z in zones.get(k, {}):
                s, e = zones[k][z]
                ax.add_patch(Rectangle((s, yy - h / 2), e - s + 1, h, facecolor=c, edgecolor="none", zorder=3))
        for key, s, e in elems[k]:
            ax.add_patch(Rectangle((s, yy - h / 2 - 0.045), max(e - s + 1, 12), h + 0.09, facecolor=ELEM[key],
                                   edgecolor="none", zorder=4))
    # B. jinggangensis sequence without a homologue in M. sp. HW-2022 (>= 30 bp)
    for r in blocks["NC_060625.1"]:
        if r["type"] == "ZPPL_only" and int(r["length"]) >= 30:
            s, e = int(r["ZPPL_start"]), int(r["ZPPL_end"])
            ax.plot([s, e], [1 - h / 2 - 0.10] * 2, color=INK, lw=1.0, solid_capstyle="butt", zorder=5)
    names = {"NC_060625.1": (it("Megophrys") + " sp. HW-2022", "NC_060625"),
             "ZPPL-1": (it("B. jinggangensis"), "this study"),
             "KT601071.1": (it("Megophrys") + " sp. FH-2015", "KT601071")}
    for k, (name, identifier) in names.items():
        color, weight = (FOCAL, "bold") if k == "ZPPL-1" else (INK, "normal")
        ax.text(-60, Y[k] + 0.04, name, ha="right", va="bottom", fontsize=6.5, color=color, fontweight=weight)
        ax.text(-60, Y[k] - 0.04, f"{identifier} · {lengths[k]:,} bp", ha="right", va="top", fontsize=5.5, color=MUTED)
    max_length = max(lengths.values())
    ax.set_xlim(0, max_length + 17); ax.set_ylim(-0.45, 2.3)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ticks = range(0, max_length + 1, 500)
    ax.set_xticks(ticks, labels=[f"{position:,}" for position in ticks])
    ax.spines["bottom"].set_bounds(0, max_length)
    ax.set_xlabel("Position in the control region (bp)")
    handles = [Patch(facecolor=Z5, label="5′ tandem-repeat zone"),
               Patch(facecolor=Z3, label="3′ repeat-rich region"),
               Patch(facecolor=RIB, label="Homologous block (≥ 40 bp)"),
               Line2D([0], [0], color=INK, lw=1.0, label="Absent from " + it("M.") + " sp. HW-2022 (≥ 30 bp)")]
    handles += [Patch(facecolor=c, label=k[0].upper() + k[1:] if k == "central motif" else k) for k, c in ELEM.items()]
    lg = fig.add_axes([0.02, 0.0, 0.96, 0.15]); lg.axis("off")
    lg.legend(handles=handles, loc="center", ncol=5, fontsize=5.5, columnspacing=1.3, handletextpad=0.45)
    save(fig, "Fig3_control_region")


if __name__ == "__main__":
    main()
