"""Fig. S4: conserved control-region elements and their detected copies (14 Megophryinae mitogenomes)."""
from collections import Counter
from math import log2

from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

from fig4_overlaps_and_elements import (
    BASE, GROUP_GAP, MISSING, REFERENCE, RH, W, X0, draw_key, load_inputs, tile,
)
from nstyle import FOCAL, INK, MM, MUTED, SANS, it, plt, save

GROUPS = (
    ("#F29C9C", ("ZPPL-1", "NC_060625.1", "KT601071.1")),
    ("#8CCB8C", (
        "PX652175.1", "NC_081000.1", "PZ130025.1", "OR522721.1",
        "OR529440.1", "OQ830573.1", "ON646614.1", "OQ830572.1",
    )),
    ("#F3C27E", ("PZ240004.1", "MZ364157.1", "NC_018785.1")),
)
ORDER = [taxon for _, group in GROUPS for taxon in group]
GROUP_OF = {taxon: index for index, (_, group) in enumerate(GROUPS) for taxon in group}
ROWS_HEIGHT = RH * len(ORDER) + GROUP_GAP * (len(GROUPS) - 1)
NAMES = {"central motif": "Central motif", "OH-like": r"O$_{\rm H}$-like"}
FONT = FontProperties(family=SANS, weight="bold")
LOGO_HEIGHT = 6


def canvas(top, bottom):
    height = top + ROWS_HEIGHT + bottom
    fig = plt.figure(figsize=(W * MM, height * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(height, 0))
    ax.axis("off")
    return fig, ax, height


def row_y(top, taxon):
    return top + RH * (ORDER.index(taxon) + 0.5) + GROUP_GAP * GROUP_OF[taxon]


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


def logo(ax, copies, x, width, base_y):
    for column, bases in enumerate(zip(*copies)):
        counts = Counter(bases)
        frequencies = {base: counts[base] / len(bases) for base in BASE if counts[base]}
        information = 2 + sum(p * log2(p) for p in frequencies.values())
        y = base_y
        for base, fraction in sorted(frequencies.items(), key=lambda item: item[1]):
            height = fraction * information / 2 * LOGO_HEIGHT
            if height < 0.05:
                continue
            glyph = TextPath((0, 0), base, size=1, prop=FONT)
            bounds = glyph.get_extents()
            transform = (Affine2D().translate(-bounds.x0, -bounds.y0)
                         .scale((width - 0.2) / bounds.width, -height / bounds.height)
                         .translate(x + column * width + 0.1, y))
            ax.add_patch(PathPatch(transform.transform_path(glyph), facecolor=BASE[base], linewidth=0))
            y -= height


def main():
    payload = load_inputs()
    expected_order = payload.get("element_order", payload["order"])
    if set(ORDER) != set(expected_order):
        raise ValueError("The CR element data do not match the figure's 14 taxa")
    top, width = 15.5, 1.22
    fig, ax, height = canvas(top, 8)
    row_labels(ax, payload["labels"], top)
    logo_bottom = top - 1.3
    axis_x = X0 - 1.2
    ax.plot([axis_x, axis_x], [logo_bottom, logo_bottom - LOGO_HEIGHT], color=INK, linewidth=0.4)
    for bits in (0, 1, 2):
        y = logo_bottom - bits / 2 * LOGO_HEIGHT
        ax.plot([axis_x - 0.6, axis_x], [y, y], color=INK, linewidth=0.4)
        ax.text(axis_x - 0.9, y, str(bits), ha="right", va="center", fontsize=5)
    ax.text(axis_x - 3.6, logo_bottom - LOGO_HEIGHT / 2, "Bits", ha="center", va="center", fontsize=5, rotation=90)

    x = X0
    for element, matches in payload["elem"].items():
        focal_hits = matches[REFERENCE]
        reference = focal_hits[0]["sequence"]
        length = len(reference)
        positions = ", ".join(f"{hit['start']:,}–{hit['end']:,}" for hit in focal_hits)
        ax.text(x, 1.4, f"{NAMES.get(element, element)} ({length} bp)", va="top", fontsize=6, fontweight="bold")
        ax.text(x, 4.2, f"nt {positions}", va="top", fontsize=5, color=MUTED)
        logo(ax, [hit["sequence"] for taxon in ORDER for hit in matches[taxon]], x, width, logo_bottom)
        for taxon in ORDER:
            y = row_y(top, taxon)
            hits = matches[taxon]
            if not hits:
                ax.plot([x + 0.3, x + length * width - 0.3], [y, y], color=MISSING, linewidth=0.6)
                continue
            for j, (base, ref_base) in enumerate(zip(hits[0]["sequence"], reference)):
                tile(ax, x + j * width, y, width, base, ref_base, taxon == REFERENCE, fontsize=4.4)
        x += (length + 2.6) * width
    draw_key(ax, height - 3.1, junctions=False)
    save(fig, "FigS4_CR_elements")


if __name__ == "__main__":
    main()
