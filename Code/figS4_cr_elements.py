"""Fig. S4: conserved control-region elements and their detected copies."""
from collections import Counter
from math import log2

from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

from fig4_overlaps_and_elements import BASE, MISSING, ORDER, REFERENCE, X0, canvas, draw_key, load_inputs, row_labels, row_y, tile
from nstyle import INK, MUTED, SANS, save

NAMES = {"central motif": "Central motif", "OH-like": r"O$_{\rm H}$-like"}
FONT = FontProperties(family=SANS, weight="bold")
LOGO_HEIGHT = 6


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
