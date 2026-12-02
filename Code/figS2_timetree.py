"""Fig. S2 chronogram from an annotated BEAST MCC tree."""
import argparse
import sys
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from fig5_tree import BANDS, OUTGROUPS, is_focal_lineage, tip_parts
from nstyle import DOUBLE, FOCAL, INK, MM, MUTED, ROOT, SKY, YELLOW, it, plt, save

sys.path.insert(0, str(ROOT / "code"))
from phylo_trees import OUTGROUP, beast_node_ages, read_annotated_tree


def draw(tree):
    tree.ladderize()
    tips = tree.get_terminals()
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

    fig = plt.figure(figsize=(DOUBLE, (len(tips) * 4.4 + 24) * MM))
    axis = fig.add_axes([0.03, 0.19, 0.96, 0.79])
    colors = {key: color for key, _, color in BANDS}
    for tip in tips:
        if tip.name.startswith(OUTGROUPS):
            group = "out"
        elif is_focal_lineage(tip.name):
            group = "focal"
        elif tip in boulenophrys:
            group = "boul"
        else:
            group = "meg"
        axis.add_patch(Rectangle((-48, y[tip] - 0.45), 48, 0.90, color=colors[group], alpha=0.42, lw=0))
        italic, roman, accession, focal = tip_parts(tip.name)
        text = axis.text(-1.2, y[tip], it(italic) + roman, va="center", fontsize=6, color=FOCAL if focal else INK)
        axis.annotate(" " + accession, xy=(1, 0.5), xycoords=text, va="center", fontsize=5.5, color=FOCAL if focal else MUTED)

    for node in tree.get_nonterminals():
        age, low, high, pp = ages[node]
        for child in node.clades:
            x = ages[child][0] if child in ages else 0
            axis.plot([age, x], [y[child], y[child]], color=INK, lw=0.6, zorder=3)
        axis.plot([age, age], [y[node.clades[0]], y[node.clades[-1]]], color=INK, lw=0.6, zorder=3)
        axis.add_patch(Rectangle((low, y[node] - 0.15), high - low, 0.3, color=SKY, alpha=0.62, lw=0, zorder=2))
        calibrated = node in calibrations
        marker = "D" if calibrated else "o"
        color = YELLOW if calibrated else INK if pp >= 0.995 else "white"
        axis.plot(age, y[node], marker=marker, color=INK, mfc=color, ms=3.2, mew=0.5, zorder=4)
        age_text = f"{age:.2f}" if age < 1 else f"{age:.1f}"
        text = f"{calibrations[node]}  {age_text}" if calibrated else age_text
        background = dict(boxstyle="square,pad=0.04", facecolor="white", edgecolor="none", alpha=0.85)
        axis.annotate(text, (age, y[node]), xytext=(-3, 3), textcoords="offset points", ha="right", va="bottom",
                      fontsize=5.5, zorder=5, bbox=background)
        if pp < 0.995:
            axis.annotate(f"PP {pp:.2f}", (age, y[node]), xytext=(-3, -3), textcoords="offset points", ha="right", va="top",
                          fontsize=5, zorder=5, bbox=background)

    max_age = max(high for _, _, high, _ in ages.values())
    last_tick = max(120, 20 * (int(max_age) // 20 + 1))
    axis.set_xlim(last_tick + 5, -50)
    axis.set_ylim(len(tips) - 0.25, -0.75)
    axis.set_yticks([])
    for spine in ("left", "right", "top"):
        axis.spines[spine].set_visible(False)
    axis.spines["bottom"].set_bounds(0, last_tick)
    axis.set_xticks(range(last_tick, -1, -20))
    axis.text(last_tick / 2, -0.078, "Time before present (Ma)", ha="center", va="top", fontsize=6.5,
              transform=axis.get_xaxis_transform())

    legend = [Patch(color=color, alpha=0.42, label=description) for _, description, color in BANDS]
    legend += [
        Patch(color=SKY, alpha=0.62, label="95% HPD"),
        Line2D([], [], marker="D", linestyle="none", color=INK, markerfacecolor=YELLOW, markersize=3.5, label="Calibrated node"),
    ]
    fig.legend(handles=legend, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.015), fontsize=5.5)
    save(fig, "FigS2_time_tree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", nargs="?", type=Path, default=ROOT / "data/trees/BEAST_MCC_chain_result.tree")
    args = parser.parse_args()
    draw(read_annotated_tree(args.tree))


if __name__ == "__main__":
    main()
