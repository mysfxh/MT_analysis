"""Fig. S2 chronogram from an annotated BEAST MCC tree, with ICS geological time scale."""
import argparse
import sys
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from fig5_tree import BANDS, OUTGROUPS, gradient_band, is_focal_lineage, tip_parts
from nstyle import DOUBLE, FOCAL, INK, MM, MUTED, ROOT, SKY, YELLOW, it, plt, save

sys.path.insert(0, str(ROOT / "code"))
from phylo_trees import OUTGROUP, beast_node_ages, read_annotated_tree

# ICS Geological Time Scale boundaries (Ma), clipped to [0, last_tick]
EPOCHS = [
    ("Early Cretaceous", 145.0, 100.5, "#9ED46E"),
    ("Late Cretaceous", 100.5, 66.0, "#B7DF8C"),
    ("Paleocene", 66.0, 56.0, "#F5B883"),
    ("Eocene", 56.0, 33.9, "#F9C99B"),
    ("Oligocene", 33.9, 23.03, "#FCDBB4"),
    ("Miocene", 23.03, 5.33, "#FFEB55"),
    ("Pli.", 5.33, 2.58, "#FFF48A"),
    ("Ple.", 2.58, 0.0, "#FFF8CC"),
]

PERIODS = [
    ("Cretaceous", 145.0, 66.0, "#8AC95A"),
    ("Paleogene", 66.0, 23.03, "#F2A96B"),
    ("Neogene", 23.03, 2.58, "#FFE033"),
    ("Q.", 2.58, 0.0, "#FFF2AE"),
]


def draw(tree):
    tree.ladderize()
    tips = tree.get_terminals()
    n_tips = len(tips)
    y = {tip: index for index, tip in enumerate(tips)}
    for node in tree.get_nonterminals(order="postorder"):
        y[node] = (y[node.clades[0]] + y[node.clades[-1]]) / 2
    ages = {node: beast_node_ages(node) for node in tree.get_nonterminals()}
    boulenophrys = set(tree.common_ancestor([tip for tip in tips if tip.name.startswith("Boulenophrys")]).get_terminals())
    if not tree.is_monophyletic([tip for tip in tips if tip.name != OUTGROUP]):
        raise ValueError("Expected the Pelobatidae–Megophryidae split in the MCC tree")
    calibrations = {
        tree.root: "C1",
        tree.common_ancestor([tip for tip in tips if tip.name != OUTGROUP]): "C2",
    }

    max_age = max(high for _, _, high, _ in ages.values())
    last_tick = max(120, 20 * (int(max_age) // 20 + 1))

    # Layout: main tree axis + bottom two-row geological time scale axis
    fig_h = (n_tips * 4.4 + 28) * MM
    fig = plt.figure(figsize=(DOUBLE, fig_h))
    # [left, bottom, width, height]
    tree_bottom = 0.165
    geo_height = 0.072
    axis = fig.add_axes([0.03, tree_bottom, 0.95, 0.81])
    geo_ax = fig.add_axes([0.03, tree_bottom - geo_height, 0.95, geo_height])

    # Alternating vertical epoch shading on the tree canvas
    y_top, y_bot = -0.65, n_tips - 0.35
    for idx, (_, start, end, _) in enumerate(EPOCHS):
        hi = min(start, last_tick)
        lo = max(end, 0.0)
        if hi <= lo:
            continue
        if idx % 2 == 0:
            axis.add_patch(Rectangle((lo, y_top), hi - lo, y_bot - y_top,
                                     facecolor="#ECECEC", edgecolor="none", alpha=0.65, zorder=0))

    # Contiguous clade background bands on the right (matching reference gradient style)
    tip_groups = {key: [] for key, _, _ in BANDS}
    for tip in tips:
        if tip.name.startswith(OUTGROUPS):
            group = "out"
        elif is_focal_lineage(tip.name):
            group = "focal"
        elif tip in boulenophrys:
            group = "boul"
        else:
            group = "meg"
        tip_groups[group].append(y[tip])

    band_x0, band_x1 = -1.2, -52.0
    for key, _, color in BANDS:
        ys = tip_groups[key]
        if not ys:
            continue
        gradient_band(axis, band_x0, band_x1, min(ys) - 0.46, max(ys) + 0.46, color, amax=0.68)

    # Tip labels
    for tip in tips:
        italic, roman, accession, focal = tip_parts(tip.name)
        text = axis.text(-2.2, y[tip], it(italic) + roman, va="center", fontsize=6,
                         color=FOCAL if focal else INK, zorder=3)
        axis.annotate(" " + accession, xy=(1, 0.5), xycoords=text, va="center", fontsize=5.5,
                      color=FOCAL if focal else MUTED, zorder=3)

    # Tree branches, 95% HPD bars, node markers, and age/PP labels
    for node in tree.get_nonterminals():
        age, low, high, pp = ages[node]
        for child in node.clades:
            x = ages[child][0] if child in ages else 0
            axis.plot([age, x], [y[child], y[child]], color=INK, lw=0.65, zorder=3)
        axis.plot([age, age], [y[node.clades[0]], y[node.clades[-1]]], color=INK, lw=0.65, zorder=3)
        axis.add_patch(Rectangle((low, y[node] - 0.16), high - low, 0.32,
                                 color=SKY, alpha=0.58, lw=0, zorder=2))

        calibrated = node in calibrations
        marker = "D" if calibrated else "o"
        color = YELLOW if calibrated else INK if pp >= 0.995 else "white"
        axis.plot(age, y[node], marker=marker, color=INK, mfc=color, ms=3.3, mew=0.55, zorder=4)

        age_text = f"{age:.2f}" if age < 1 else f"{age:.1f}"
        label = f"{calibrations[node]}  {age_text}" if calibrated else age_text
        background = dict(boxstyle="square,pad=0.04", facecolor="white", edgecolor="none", alpha=0.82)
        axis.annotate(label, (age, y[node]), xytext=(-3, 3), textcoords="offset points",
                      ha="right", va="bottom", fontsize=5.5, zorder=5, bbox=background)
        if pp < 0.995:
            axis.annotate(f"{pp:.2f}", (age, y[node]), xytext=(-3, -3), textcoords="offset points",
                          ha="right", va="top", fontsize=5, color=MUTED, zorder=5, bbox=background)

    # Tree axis styling (shared x-limits with geological time scale)
    xlim = (last_tick, -53)
    axis.set_xlim(*xlim)
    axis.set_ylim(y_bot, y_top)
    axis.set_yticks([])
    axis.set_xticks([])
    for spine in ("left", "right", "top", "bottom"):
        axis.spines[spine].set_visible(False)

    # Lower-left legend (under the outgroup branches, matching the reference figure)
    legend_handles = [
        Patch(facecolor=SKY, alpha=0.58, edgecolor="none", label="95% HPD of node age"),
        Line2D([], [], marker="D", linestyle="none", color=INK, markerfacecolor=YELLOW,
               markersize=3.6, markeredgewidth=0.55, label="Calibrated node"),
        Line2D([], [], marker="o", linestyle="none", color=INK, markerfacecolor=INK,
               markersize=3.0, markeredgewidth=0.55, label="Posterior probability = 1.00"),
        Line2D([], [], marker="o", linestyle="none", color=INK, markerfacecolor="white",
               markersize=3.0, markeredgewidth=0.55, label="Posterior probability < 1 (value shown)"),
    ] + [
        Patch(facecolor=color, alpha=0.68, edgecolor="none", label=description)
        for _, description, color in BANDS
    ]
    leg = axis.legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(0.005, 0.02),
        fontsize=5.5,
        frameon=False,
        handlelength=1.4,
        handleheight=0.85,
        labelspacing=0.45,
        borderpad=0.2,
    )
    for text_obj, handle in zip(leg.get_texts(), legend_handles):
        if "jinggangensis" in handle.get_label():
            text_obj.set_color(FOCAL)

    # Two-row geological time scale bar (top: Epochs, bottom: Periods)
    geo_ax.set_xlim(*xlim)
    geo_ax.set_ylim(0, 2)
    geo_ax.set_yticks([])
    for spine in ("left", "right", "top"):
        geo_ax.spines[spine].set_visible(False)
    geo_ax.spines["bottom"].set_bounds(0, last_tick)
    geo_ax.set_xticks(range(last_tick, -1, -20))
    geo_ax.tick_params(axis="x", which="major", direction="out", length=2.5, width=0.55, pad=2, labelsize=6)
    geo_ax.text(last_tick / 2, -0.58, "Time before present (Ma)",
                ha="center", va="top", fontsize=6.5, transform=geo_ax.get_xaxis_transform())

    for name, start, end, col in EPOCHS:
        hi = min(start, last_tick)
        lo = max(end, 0.0)
        if hi <= lo:
            continue
        geo_ax.add_patch(Rectangle((lo, 1.0), hi - lo, 1.0,
                                   facecolor=col, edgecolor="white", lw=0.45, zorder=2))
        mid = (hi + lo) / 2
        width = hi - lo
        fs = 4.6 if width < 4 else 5.2 if width < 12 else 5.5
        geo_ax.text(mid, 1.5, name, ha="center", va="center", fontsize=fs, color=INK, zorder=3)

    for name, start, end, col in PERIODS:
        hi = min(start, last_tick)
        lo = max(end, 0.0)
        if hi <= lo:
            continue
        geo_ax.add_patch(Rectangle((lo, 0.0), hi - lo, 1.0,
                                   facecolor=col, edgecolor="white", lw=0.45, zorder=2))
        mid = (hi + lo) / 2
        width = hi - lo
        fs = 4.8 if width < 4 else 5.6
        geo_ax.text(mid, 0.5, name, ha="center", va="center", fontsize=fs, color=INK, zorder=3)

    save(fig, "FigS2_time_tree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", nargs="?", type=Path, default=ROOT / "data/trees/BEAST_MCC_chain_result.tree")
    args = parser.parse_args()
    draw(read_annotated_tree(args.tree))


if __name__ == "__main__":
    main()
