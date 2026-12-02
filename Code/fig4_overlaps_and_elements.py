"""Fig. 4: ATP8/ATP6 and ND4L/ND4 overlaps in 15 mitogenomes."""
import json

from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

from nstyle import DATA, FOCAL, INK, MM, MUTED, it, plt, save

BASE = {"A": "#5DB85C", "C": "#4F8FD8", "G": "#F5B335", "T": "#E8534A"}
BASE_TEXT = {"A": "white", "C": "white", "G": "#3A2A00", "T": "white"}
SAME, MISSING = "#E3E3E3", "#BDBDBD"
CDS, OVERLAP = "#9693E8", "#E07B00"
REFERENCE = "ZPPL-1"
GROUPS = (
    ("#F29C9C", ("ZPPL-1", "NC_060625.1", "KT601071.1")),
    ("#8CCB8C", (
        "PX652175.1", "NC_081000.1", "PZ130025.1", "OR522721.1",
        "OR529440.1", "OQ830573.1", "ON646614.1", "OQ830572.1",
    )),
    ("#F3C27E", ("PZ240004.1", "MZ364157.1", "NC_018785.1", "PZ542250.1")),
)
ORDER = [taxon for _, group in GROUPS for taxon in group]
GROUP_OF = {taxon: index for index, (_, group) in enumerate(GROUPS) for taxon in group}
W, X0 = 183, 42
RH, TH, GROUP_GAP = 1.75, 1.42, 0.9
ROWS_HEIGHT = RH * len(ORDER) + GROUP_GAP * (len(GROUPS) - 1)


def load_inputs():
    payload = json.loads((DATA / "motifs.json").read_text(encoding="utf-8"))
    if set(ORDER) != set(payload["order"]):
        raise ValueError("The motif and junction data do not match the figure's 15 taxa")
    return payload


def canvas(top, bottom):
    height = top + ROWS_HEIGHT + bottom
    fig = plt.figure(figsize=(W * MM, height * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(height, 0))
    ax.axis("off")
    return fig, ax, height


def row_y(top, taxon):
    return top + RH * (ORDER.index(taxon) + 0.5) + GROUP_GAP * GROUP_OF[taxon]


def tile(ax, x, y, width, base, reference, is_reference, fontsize=5):
    same = base == reference and not is_reference
    color = SAME if same else BASE.get(base, MISSING)
    ax.add_patch(Rectangle((x + 0.11, y - TH / 2), width - 0.22, TH, facecolor=color, linewidth=0))
    if not same:
        ax.text(x + width / 2, y + 0.04, base, ha="center", va="center", fontsize=fontsize,
                fontweight="bold", color=BASE_TEXT.get(base, "white"))


def row_labels(ax, names, top):
    for color, group in GROUPS:
        y0 = row_y(top, group[0]) - RH / 2 - 0.2
        y1 = row_y(top, group[-1]) + RH / 2 + 0.2
        ax.add_patch(FancyBboxPatch((0.6, y0), X0 - 1.6, y1 - y0,
                                    boxstyle="round,pad=0,rounding_size=0.8",
                                    facecolor=color, alpha=0.30, linewidth=0))
    for taxon in ORDER:
        label = names[taxon]
        if taxon == REFERENCE:
            name, accession, color = it("B. jinggangensis"), "this study", FOCAL
        else:
            genus, remainder = label.split(" ", 1)
            name = it(genus) + " " + remainder if remainder.startswith("sp.") else it(genus[0] + ". " + remainder)
            accession, color = taxon.rsplit(".", 1)[0], INK
        y = row_y(top, taxon)
        ax.text(29, y, name, ha="right", va="center", fontsize=5.5, color=color)
        ax.text(30, y, accession, ha="left", va="center", fontsize=5, color=MUTED if taxon != REFERENCE else FOCAL)


def draw_key(ax, y, *, junctions):
    ax.text(X0, y, "Bases differing from " + it("B. jinggangensis"), fontsize=5.5, va="center")
    x = X0 + 39
    for base in "ACGT":
        tile(ax, x, y, 1.8, base, "", True)
        x += 2
    x += 3
    tile(ax, x, y, 1.8, "A", "A", False)
    ax.text(x + 2.6, y, "Identical", fontsize=5.5, va="center")
    x += 16
    if junctions:
        ax.add_patch(Rectangle((x, y - 0.8), 3.2, 1.6, fill=False, edgecolor=OVERLAP, linewidth=0.65))
        label = "Shared by both genes"
    else:
        ax.plot([x, x + 3.2], [y, y], color=MISSING, linewidth=0.6)
        label = "Element undetected"
    ax.text(x + 4.3, y, label, fontsize=5.5, va="center")


def arrow(ax, start, end, y, name):
    head, half_height = 1.4, 1
    vertices = [(start, y - half_height), (end - head, y - half_height), (end, y),
                (end - head, y + half_height), (start, y + half_height)]
    ax.add_patch(Polygon(vertices, closed=True, facecolor=CDS, linewidth=0))
    ax.text((start + end - head) / 2, y, name, color="white", ha="center", va="center", fontsize=5.5, fontweight="bold")


def main():
    payload = load_inputs()
    top, width = 14, 1.7
    fig, ax, height = canvas(top, 8)
    row_labels(ax, payload["labels"], top)
    x = X0
    for junction, sequences in payload["junc"].items():
        upstream, downstream = junction.split("/")
        ref_overlap, ref_context = sequences[REFERENCE]
        context_end = x + len(ref_context) * width
        overlap_start = x + 12 * width
        ax.text(x, 1.2, junction, fontsize=6.5, fontweight="bold", va="top")
        arrow(ax, x, overlap_start + len(ref_overlap) * width, 5.3, upstream)
        arrow(ax, overlap_start, context_end, 8.3, downstream)
        ax.text(context_end + 1.2, top - 1.5, "bp", fontsize=5, va="bottom", color=MUTED)
        for taxon in ORDER:
            y = row_y(top, taxon)
            overlap, context = sequences[taxon]
            for j, base in enumerate(context):
                reference = ref_context[j] if j < len(ref_context) else ""
                tile(ax, x + j * width, y, width, base, reference, taxon == REFERENCE)
            if overlap:
                ax.add_patch(Rectangle((overlap_start, y - TH / 2), len(overlap) * width, TH,
                                       fill=False, edgecolor=OVERLAP, linewidth=0.55))
            ax.text(context_end + 1.2, y, str(len(overlap)), fontsize=5, va="center",
                    color=FOCAL if taxon == REFERENCE else INK)
        x = context_end + 12
    draw_key(ax, height - 3.1, junctions=True)
    save(fig, "Fig4_overlap_junctions")


if __name__ == "__main__":
    main()
