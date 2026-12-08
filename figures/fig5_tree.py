"""Fig. 5 and Fig. S1: maximum-likelihood trees of the 19 mitogenomes, rooted with Pelobates cultripes.
Fig. 5: 13 PCGs + 2 rRNAs (13,809 bp); IQ-TREE ML topology with SH-aLRT/UFBoot and MrBayes posterior probabilities
        (data/trees/ML_mito_with_BI_PP.tre).
Fig. S1: all 37 genes outside the control region (15,343 bp); SH-aLRT/UFBoot (data/trees/ML_mito37.treefile).
Filled circles mark fully supported nodes (SH-aLRT >= 99.9, UFBoot = 100 and, for Fig. 5, PP = 1.00); other nodes carry
their values. Names are those in GenBank."""
import argparse
import re
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.patches import Rectangle
from nstyle import *
from nstyle import ROOT


class N:
    def __init__(s):
        s.ch, s.name, s.bl, s.sup, s.par = [], "", 0.0, "", None


def parse(nw):
    nw = nw.strip().rstrip(";")
    root = N(); cur = root; stack = []
    for t in re.findall(r"\(|\)|,|[^(),]+", nw):
        if t == "(":
            n = N(); n.par = cur; cur.ch.append(n); stack.append(cur); cur = n
        elif t == ",":
            p = stack[-1]; n = N(); n.par = p; p.ch.append(n); cur = n
        elif t == ")":
            cur = stack.pop()
        else:
            lab, _, bl = t.partition(":")
            if cur.ch: cur.sup = lab
            else: cur.name = lab
            cur.bl = float(bl) if bl else 0.0
    return root


def leaves(n):
    return [n] if not n.ch else [l for c in n.ch for l in leaves(c)]


def reroot(nw, outgroup):
    """Root on the branch above the tip `outgroup`, moving support labels with their branches."""
    r = parse(nw)
    O = next(l for l in leaves(r) if l.name.startswith(outgroup))
    path = [O]
    while path[-1].par: path.append(path[-1].par)
    old = {id(n): (n.bl, n.sup) for n in path}
    for i in range(1, len(path)):
        nd = path[i]; nd.ch.remove(path[i - 1])
        if i + 1 < len(path):
            up = path[i + 1]; nd.ch.append(up); up.par = nd; up.bl, up.sup = old[id(nd)]
    oldroot = path[-1]
    if len(oldroot.ch) == 1:
        c = oldroot.ch[0]; p = oldroot.par; p.ch[p.ch.index(oldroot)] = c; c.par = p; c.bl += oldroot.bl
    R = N(); p1 = path[1]; R.ch = [O, p1]; O.par = p1.par = R
    O.bl = p1.bl = old[id(O)][0] / 2; p1.sup = ""
    return R


def ladderize(n):
    for c in n.ch: ladderize(c)
    n.ch.sort(key=lambda c: len(leaves(c)))


def tip_parts(name):
    """(italic part, roman part, accession, is_focal)"""
    if name.startswith("ZPPL"): return "Boulenophrys jinggangensis", "", "this study", True
    m = re.match(r"^(.+?)_((?:NC_\d+)|(?:[A-Z]{1,2}\d{5,8}))$", name)
    sp, acc = m.group(1), m.group(2)
    if "_sp_" in sp:
        g, _, code = sp.split("_", 2); return g, f" sp. {code}", acc, False
    return sp.replace("_", " "), "", acc, False


def full(sup, three):
    p = sup.split("/")
    try:
        ok = float(p[0]) >= 99.9 and float(p[1]) >= 100
        if three: ok = ok and p[2] not in ("-", "") and float(p[2]) >= 0.995
        return ok
    except (ValueError, IndexError):
        return False


def fmt(sup, three):
    p = sup.split("/")
    s = f"{float(p[0]):g}/{p[1]}"
    if three: s += "/" + ("–" if p[2] in ("-", "") else f"{float(p[2]):.2f}")
    return s


# ---------------------------------------------------------------- clade bands and bar columns
BANDS = [  # (key, legend text, colour)
    ("out", "Outgroups", "#8FB3E0"),
    ("meg", "Other Megophryinae", "#F3C27E"),
    ("boul", it("Boulenophrys") + " clade", "#8CCB8C"),
    ("focal", "Lineage of " + it("B. jinggangensis"), "#F29C9C"),
]
OUTGROUPS = ("Pelobates", "Leptobrachium", "Leptobrachella")
LEN_COL, AT_COL = "#9BD39B", "#F7B48E"
LEN_AX, AT_AX = (14000, 19000), (55.0, 62.0)


def mrca(root, tips):
    nd = tips[0]
    while not set(tips) <= set(leaves(nd)): nd = nd.par
    return nd


def is_focal_lineage(name):
    return name.startswith("ZPPL") or "HW-2022" in name or "FH-2015" in name


def genome_stats():
    """Length and A+T (%) per accession, from the comparative composition table (Table S1)."""
    import csv
    path = ROOT / "results/mitogenome_summary.csv"
    out = {}
    with path.open(encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            key = "ZPPL" if row["Taxon"].startswith("ZPPL-1") else row["Accession"].split(".")[0]
            out[key] = (int(row["Length"]), float(row["AT"]))
    return out


def gradient_band(ax, x0, x1, y0, y1, color, amax=0.75):
    """Horizontal band that fades in from x0 (transparent) to x1 (colour), as in the reference figures."""
    rgb = matplotlib.colors.to_rgb(color)
    img = np.zeros((1, 256, 4)); img[..., :3] = rgb; img[0, :, 3] = np.linspace(0, 1, 256) ** 0.8 * amax
    ax.imshow(img, extent=(x0, x1, y1, y0), aspect="auto", interpolation="bilinear", zorder=0)


def draw(root, name, three, bars=False, scale=0.1):
    ladderize(root)
    L = leaves(root); n = len(L)
    for i, l in enumerate(L): l.y = float(i)

    def pos(nd, x0):
        nd.x = x0 + nd.bl
        for c in nd.ch: pos(c, nd.x)
        if nd.ch: nd.y = (nd.ch[0].y + nd.ch[-1].y) / 2
    root.bl = 0.0; pos(root, 0.0)
    xmax = max(l.x for l in L)

    # layout in millimetres
    W = (DOUBLE if bars else MID) / MM
    X0, TW = 2.0, 60.0                       # tree origin and width
    LAB = X0 + TW + 3.0                      # tip labels
    BAND_END = LAB + 45.0
    C1, C2, CW = BAND_END + 3.5, BAND_END + 39.0, 31.0   # bar columns (x start) and width
    X = lambda x: X0 + x / xmax * TW
    row = 4.5
    top, bottom = (1.9 if bars else 0.6), 2.4
    fig = plt.figure(figsize=(W * MM, (n + top + bottom) * row * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    ax.set_xlim(0, W); ax.set_ylim(n - 0.5 + bottom, -0.5 - top)

    # clade bands
    tips = {k: [] for k, _, _ in BANDS}
    meg_root = mrca(root, [l for l in L if not l.name.startswith(OUTGROUPS)])
    boul_root = mrca(root, [l for l in L if l.name.startswith("Boulenophrys")])
    focal_root = mrca(root, [l for l in L if is_focal_lineage(l.name)])
    for l in L:
        if l.name.startswith(OUTGROUPS): tips["out"].append(l)
        elif is_focal_lineage(l.name): tips["focal"].append(l)
        elif l in leaves(boul_root): tips["boul"].append(l)
        else: tips["meg"].append(l)
    start = {"out": root.x, "meg": meg_root.x, "boul": boul_root.x, "focal": focal_root.x}
    for k, _, col in BANDS:
        ys = [l.y for l in tips[k]]
        assert max(ys) - min(ys) == len(ys) - 1, f"band {k} is not contiguous"
        gradient_band(ax, X(start[k]) - 1.5, BAND_END, min(ys) - 0.47, max(ys) + 0.47, col)

    # branches and support: dots for full support, values elsewhere (above the branch, or below it if a dot is in the way)
    inner = []
    def collect(nd):
        if nd.ch and nd is not root and nd.sup: inner.append(nd)
        for c in nd.ch: collect(c)
    collect(root)
    dots = [(X(nd.x), nd.y) for nd in inner if full(nd.sup, three)]

    def rec(nd):
        for c in nd.ch:
            ax.plot([X(nd.x), X(c.x)], [c.y, c.y], color=INK, lw=0.6, solid_capstyle="butt", zorder=2)
            rec(c)
        if nd.ch:
            ax.plot([X(nd.x)] * 2, [nd.ch[0].y, nd.ch[-1].y], color=INK, lw=0.6, solid_capstyle="projecting", zorder=2)
    rec(root)
    for x, y in dots:
        ax.plot(x, y, "o", ms=2.6, color=INK, mec="white", mew=0.3, zorder=4)
    for nd in inner:
        if full(nd.sup, three): continue
        txt = fmt(nd.sup, three); xr = X(nd.x) - 0.6; xl = xr - len(txt) * 1.0
        hit = any(xl - 0.8 < x < xr + 0.8 and nd.y - 0.65 < y < nd.y for x, y in dots)
        ax.text(xr, nd.y + (0.12 if hit else -0.12), txt, ha="right", va="top" if hit else "bottom", fontsize=5,
                color=INK, zorder=3.5, bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none", alpha=0.85))

    # tip labels
    for l in L:
        itp, rom, acc, foc = tip_parts(l.name)
        ax.plot([X(l.x) + 0.6, LAB - 0.6], [l.y, l.y], color="#9E9E9E", lw=0.3, ls=(0, (1, 1.5)), zorder=1)
        lab = it(itp) + rom
        t = ax.text(LAB, l.y, lab, va="center", fontsize=6, color=FOCAL if foc else INK, zorder=3)
        ax.annotate(" " + acc, xy=(1, 0.5), xycoords=t, va="center", fontsize=5.5, color=FOCAL if foc else MUTED)

    # legend (lower left, under the long outgroup branches)
    ly = n - 0.5 - len(BANDS) * 0.95
    for i, (k, text, col) in enumerate(BANDS):
        y = ly + i * 0.95
        ax.add_patch(Rectangle((X0, y - 0.32), 3.2, 0.64, facecolor=col, edgecolor="none"))
        ax.text(X0 + 4.4, y, text, va="center", fontsize=6, color=FOCAL if k == "focal" else INK)

    # scale bar
    yb = n + 0.55
    ax.plot([X0, X(scale)], [yb, yb], color=INK, lw=0.6, solid_capstyle="butt")
    ax.text((X0 + X(scale)) / 2, yb + 0.35, f"{scale:g} substitutions per site", ha="center", va="top", fontsize=5.5)

    # bar columns: genome length and A+T content
    if bars:
        st = genome_stats()
        for cx, title, (lo, hi), col, ticks, tick_fmt in (
                (C1, "Length (bp)", LEN_AX, LEN_COL, (14000, 16000, 18000), "{:,.0f}"),
                (C2, "A+T content (%)", AT_AX, AT_COL, (56, 58, 60, 62), "{:g}")):
            ax.text(cx, -1.25, title, fontsize=6.5, fontweight="bold", va="center")
            for l in L:
                acc = "ZPPL" if l.name.startswith("ZPPL") else tip_parts(l.name)[2]
                foc = l.name.startswith("ZPPL")
                if acc not in st:
                    if cx == C1:
                        ax.text(cx + 0.8, l.y, "partial genome", fontsize=5.5, style="italic", color=MUTED, va="center")
                    continue
                v = st[acc][0] if cx == C1 else st[acc][1]
                w = (v - lo) / (hi - lo) * CW
                alpha = 0.55 if acc == "KP728257" else 1.0
                ax.add_patch(Rectangle((cx, l.y - 0.33), w, 0.66, facecolor=col, edgecolor="none",
                                       alpha=alpha, zorder=1))
                ax.text(cx + 0.8, l.y, f"{v:,}" if cx == C1 else f"{v:.2f}", fontsize=5.5, va="center", zorder=2,
                        color=FOCAL if foc else INK, fontweight="bold" if foc else "normal")
            ya = n - 0.35
            ax.plot([cx, cx + CW], [ya, ya], color=INK, lw=0.5, solid_capstyle="butt")
            for tv in ticks:
                tx = cx + (tv - lo) / (hi - lo) * CW
                ax.plot([tx, tx], [ya, ya + 0.22], color=INK, lw=0.5)
                ax.text(tx, ya + 0.32, tick_fmt.format(tv), ha="center", va="top", fontsize=5)
            ax.plot([cx, cx], [-0.6, ya], color=INK, lw=0.5, solid_capstyle="butt")
    save(fig, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures", nargs="*", choices=["fig5", "figS1"])
    parser.add_argument("--ml-bi-tree", type=Path, default=ROOT / "data/trees/ML_mito_with_BI_PP.tre")
    parser.add_argument("--all-gene-tree", type=Path, default=ROOT / "data/trees/ML_mito37.treefile")
    args = parser.parse_args()
    which = args.figures or ["fig5", "figS1"]
    if "fig5" in which:
        nw = args.ml_bi_tree.read_text()
        draw(reroot(nw, "Pelobates"), "Fig5_mitogenome_tree", three=True, bars=True)
    if "figS1" in which:
        nw = args.all_gene_tree.read_text()
        draw(reroot(nw, "Pelobates"), "FigS1_mitogenome_tree_37genes", three=False)


if __name__ == "__main__":
    main()
