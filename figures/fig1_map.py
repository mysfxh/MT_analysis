"""Fig. 1: circular map of the B. jinggangensis mitogenome.

The ring radii were measured on the reference (outer circle = 1): from the outside in, between five thin grey circles,
  * small ticks outside the outer circle (every 500 bp);
  * the H-strand gene track (0.934-1.000) and the L-strand gene track (0.870-0.934); genes are arrows in the
    direction of transcription, coloured as CDS, tRNA, rRNA and control region; all names outside the map (bold),
    tRNAs as one-letter codes on leader lines;
  * GC skew, (G - C)/(G + C), directly inside the gene tracks (0.750-0.870, baseline in the middle), drawn as the
    deviation from the genome-wide GC skew: green above, purple below, so that the two colours alternate as in the
    reference (the raw values of this genome are negative almost everywhere; --skew-baseline zero draws them);
  * GC content (0.627-0.750), drawn as the deviation from the genome-wide GC content (black);
    both in sliding windows (WIN, STEP);
  * a ruler circle (0.627) with ticks every 500 bp and kbp labels inside. The centre shows the species name
    and genome length by default. An author-supplied photo can be added with --photo.

Default inputs:
  data/gene_coordinates.csv        columns Gene, Type, Start, End, Strand (H/L)
  data/mitogenome.fasta            assembled mitogenome, record 'ZPPL'

Any of them can be replaced on the command line, so the script also draws other mitogenomes:
  python3 fig1_map.py --fasta my.fasta --record seq1 --genes my_genes.csv --photo my_animal.png \
                      --name "Genus species" --out My_map
Type must be one of PCG, tRNA, rRNA, control region; tRNA genes are named like trnLeu2(UUR), trnPhe.
Output: <out>.pdf (vector) and <out>.png (600 dpi) in the figures folder.
"""
import argparse, csv, math
import numpy as np
from PIL import Image
from matplotlib.patches import Polygon
from nstyle import *
from nstyle import ROOT

# ---------------------------------------------------------------- appearance (colours sampled from the reference)
COLORS = {"PCG": "#9693E8", "tRNA": "#E2A6E6", "rRNA": "#E34649", "control region": "#F2B33D"}
LEGEND_NAMES = {"PCG": "CDS", "tRNA": "tRNA", "rRNA": "rRNA", "control region": "Control region"}
SKEW_POS, SKEW_NEG, GC_COL = "#009600", "#960096", "#000000"
RING = "#B4B4B4"                        # thin grey circles
WIN, STEP = 500, 10                     # sliding window and step (bp) for GC content and GC skew (smooth like the reference)

R1 = 1.000                              # outer circle                      (radii measured on the reference)
R_HL = 0.934                            # circle between the H-strand and the L-strand gene tracks
R_LI = 0.870                            # inner circle of the L-strand track = outer edge of the GC-skew track
PAD = 0.003                             # gap between a gene box and the circles around it
R_SK_IN = 0.750                         # inner edge of the GC-skew track = outer edge of the GC-content track
R_KB = 0.627                            # ruler circle = inner edge of the GC-content track
PHOTO_H = 0.92                          # photo height (outer circle radius = 1)
LIM = 1.25                              # half-width of the drawing area
FIG_W, FIG_H = DOUBLE, 140 * MM
MAP_W = FIG_H                           # the map is a square of FIG_H x FIG_H on the left; legend on the right
UNIT_MM = MAP_W / MM / (2 * LIM)        # mm per data unit
BIG, SMALL = 9.5, 9.0                   # label sizes (pt): gene names, tRNA letters (as large as in the reference)
KB_SIZE = 6.0                           # kbp labels of the ruler

ONE = {"Phe": "F", "Val": "V", "Leu": "L", "Ile": "I", "Gln": "Q", "Met": "M", "Trp": "W", "Ala": "A", "Asn": "N",
       "Cys": "C", "Tyr": "Y", "Ser": "S", "Asp": "D", "Lys": "K", "Gly": "G", "Arg": "R", "His": "H", "Glu": "E",
       "Thr": "T", "Pro": "P"}
BIG_NAMES = {"12S": "12S rRNA", "16S": "16S rRNA", "CR": "Control region"}


# ---------------------------------------------------------------- input
def read_fasta(path, record):
    seq, keep, first = [], False, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            first = first or name
            keep = name == (record or first)
            continue
        if keep: seq.append(line.strip().upper())
    return "".join(seq)


def read_genes(path):
    genes = list(csv.DictReader(open(path, encoding="utf-8-sig")))
    for g in genes: g["s"], g["e"] = int(g["Start"]), int(g["End"])
    return genes


def label_of(g):
    name = g["Gene"]
    if g["Type"] == "tRNA":
        aa = name[3:6]; tag = ONE.get(aa, aa)
        if aa == "Leu": tag += "1" if "CUN" in name else "2"
        if aa == "Ser": tag += "1" if "AGY" in name else "2"
        return tag
    return BIG_NAMES.get(name, name)


def windows(seq, skew_baseline="mean"):
    """GC skew and GC content in sliding windows around the circle, both minus their genome-wide value;
    with skew_baseline='zero' the GC skew is returned as it is."""
    L = len(seq); ss = seq + seq[:WIN]
    gc, sk = [], []
    for s0 in range(0, L, STEP):
        w = ss[s0:s0 + WIN]; g, c = w.count("G"), w.count("C")
        gc.append((g + c) / len(w)); sk.append((g - c) / (g + c) if g + c else 0.0)
    G, C = seq.count("G"), seq.count("C")
    mids = np.arange(0, L, STEP) + WIN / 2
    sk = np.array(sk) - ((G - C) / (G + C) if skew_baseline == "mean" else 0.0)
    return mids, sk, np.array(gc) - (G + C) / L


# ---------------------------------------------------------------- geometry
def ang(pos, L):
    """Degrees counter-clockwise from +x; position 0 at 12 o'clock, the genome running clockwise."""
    return 90.0 - 360.0 * pos / L


def xy(r, a):
    return r * math.cos(math.radians(a)), r * math.sin(math.radians(a))


def arc(r, a1, a2, n=None):
    n = n or max(3, int(abs(a2 - a1) * 3))
    t = np.radians(np.linspace(a1, a2, n))
    return np.c_[r * np.cos(t), r * np.sin(t)]


def track(g):
    """Inner and outer radius of a gene box: H strand in the outer track, L strand in the inner one."""
    return (R_HL + PAD, R1 - PAD) if g["Strand"] == "H" else (R_LI + PAD, R_HL - PAD)


def arrow(g, L):
    """Gene as an arrow: clockwise (H strand) or counter-clockwise (L strand)."""
    a_s, a_e = ang(g["s"] - 1, L), ang(g["e"], L)      # a_s > a_e
    tip = min(0.42 * (a_s - a_e), 1.3)
    r0, r1 = track(g); rm = (r0 + r1) / 2
    if g["Strand"] == "H":
        pts = np.r_[arc(r1, a_s, a_e + tip), [xy(rm, a_e)], arc(r0, a_e + tip, a_s)]
    else:
        pts = np.r_[arc(r1, a_s - tip, a_e), arc(r0, a_e, a_s - tip), [xy(rm, a_s)]]
    return Polygon(pts, closed=True, facecolor=COLORS[g["Type"]], edgecolor="none", lw=0, zorder=2)


def text_deg(text, size, r, upright):
    """Angular room (degrees) a label needs at radius r: tangential labels by their length, upright ones by size."""
    w_mm = len(text) * 0.66 * size * 0.3528
    h_mm = size * 0.3528
    room = max(w_mm, 0.95 * h_mm) if upright else w_mm
    return math.degrees((room + 0.8) / (r * UNIT_MM))


def spread(angles, widths):
    """Shift label angles (clockwise order, i.e. decreasing) apart until neighbours do not overlap."""
    a = list(angles)
    for _ in range(500):
        moved = False
        for i in range(len(a) - 1):
            need = (widths[i] + widths[i + 1]) / 2
            gap = a[i] - a[i + 1]
            if gap < need - 1e-9:
                d = (need - gap) / 2; a[i] += d; a[i + 1] -= d; moved = True
        if not moved: break
    return a


def tangential(ax, text, r, a, va_out=True, size=BIG, color=INK):
    """Bold text along the circle, upright on both halves; va_out: it grows away from the centre."""
    top = math.sin(math.radians(a)) >= -0.06       # names just below 9 or 3 o'clock still read like the upper half
    rot = a - 90 if top else a + 90
    va = ("bottom" if top else "top") if va_out else "center"
    x, y = xy(r, a)
    ax.text(x, y, text, rotation=rot, rotation_mode="anchor", ha="center", va=va, fontsize=size,
            fontweight="bold", color=color, zorder=5)


def upright(ax, text, r, a, size=SMALL):
    c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
    ha = "left" if c > 0.2 else ("right" if c < -0.2 else "center")
    va = "bottom" if s > 0.6 else ("top" if s < -0.6 else "center")
    x, y = xy(r, a)
    ax.text(x, y, text, ha=ha, va=va, fontsize=size, fontweight="bold", color=INK, zorder=5)


# ---------------------------------------------------------------- drawing
def draw_labels(ax, genes, L):
    """All names outside the map, as in the reference: genes along the circle, tRNAs upright on leader lines."""
    r_big, r_trna = R1 + 0.022, R1 + 0.09
    items = []
    for g in genes:
        lab = label_of(g); a0 = ang((g["s"] - 1 + g["e"]) / 2, L)
        is_t = g["Type"] == "tRNA"
        items.append(dict(lab=lab, a0=a0, t=is_t, g=g,
                          w=text_deg(lab, SMALL if is_t else BIG, r_trna if is_t else r_big, is_t)))
    items.sort(key=lambda d: -d["a0"])                 # clockwise from the top
    new = spread([d["a0"] for d in items], [d["w"] for d in items])
    for d, a1 in zip(items, new):
        if d["t"]:
            edge = track(d["g"])[1]
            p0, p1, p2 = xy(edge, d["a0"]), xy(R1 + 0.035, d["a0"]), xy(r_trna, a1)
            ax.plot([p0[0], p1[0], p2[0]], [p0[1], p1[1], p2[1]], color=INK, lw=0.5, solid_capstyle="butt", zorder=4)
            upright(ax, d["lab"], r_trna + 0.01, a1)
        else:
            tangential(ax, d["lab"], r_big, a1)


def draw_track(ax, mids, vals, L, base, amp, pos_col, neg_col):
    a = np.radians(ang(mids, L)); a = np.r_[a, a[:1] - 2 * np.pi]
    v = np.r_[vals, vals[:1]] / np.abs(vals).max() * amp
    r = base + v
    xb, yb = base * np.cos(a), base * np.sin(a)
    for col, keep in ((pos_col, v >= 0), (neg_col, v <= 0)):
        rr = np.where(keep, r, base)
        ax.fill(np.r_[rr * np.cos(a), xb[::-1]], np.r_[rr * np.sin(a), yb[::-1]], color=col, lw=0, zorder=2)


def circle(ax, r, **kw):
    th = np.linspace(0, 2 * np.pi, 1440)
    ax.plot(r * np.cos(th), r * np.sin(th), **{"color": RING, "lw": 0.5, "zorder": 1, **kw})


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--fasta", default=ROOT / "data/mitogenome.fasta")
    p.add_argument("--record", default="ZPPL", help="FASTA record to draw (default: the sample of this study)")
    p.add_argument("--genes", default=ROOT / "data/gene_coordinates.csv")
    p.add_argument("--photo", default="", help="RGBA image for the centre (default: none)")
    p.add_argument("--name", default="Boulenophrys jinggangensis", help="species name for the centre (no photo)")
    p.add_argument("--focal", action=argparse.BooleanOptionalAction, default=True,
                   help="write the name in red (the sample of this study)")
    p.add_argument("--skew-baseline", choices=["mean", "zero"], default="mean",
                   help="GC skew as deviation from the genome-wide value (default) or raw, around zero")
    p.add_argument("--out", default="Fig1_mitogenome_map")
    args = p.parse_args()

    seq = read_fasta(args.fasta, args.record); L = len(seq)
    genes = read_genes(args.genes)

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax = fig.add_axes([0, 0, MAP_W / FIG_W, 1]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM)

    # circles and gene tracks
    for r in (R1, R_HL, R_LI, R_SK_IN, R_KB): circle(ax, r)
    for g in genes: ax.add_patch(arrow(g, L))
    for pos in range(500, L, 500):                     # small ticks outside the outer circle
        a = ang(pos, L); (x0, y0), (x1, y1) = xy(R1, a), xy(R1 + 0.012, a)
        ax.plot([x0, x1], [y0, y1], color=RING, lw=0.5, zorder=1)
    draw_labels(ax, genes, L)

    # GC skew and GC content
    mids, skew, gc_dev = windows(seq, args.skew_baseline)
    sk_base = (R_LI + R_SK_IN) / 2; gc_base = (R_SK_IN + R_KB) / 2
    draw_track(ax, mids, skew, L, sk_base, (R_LI - R_SK_IN) / 2 - 0.004, SKEW_POS, SKEW_NEG)
    draw_track(ax, mids, gc_dev, L, gc_base, (R_SK_IN - R_KB) / 2 - 0.004, GC_COL, GC_COL)

    # ruler: ticks every 500 bp, labels every 2 kbp
    for k in range(0, 2 * L // 1000 + 1):
        pos = k * 500
        if pos >= L: break
        a = ang(pos, L); major = pos % 2000 == 0
        (x0, y0), (x1, y1) = xy(R_KB, a), xy(R_KB - (0.024 if major else 0.012), a)
        ax.plot([x0, x1], [y0, y1], color="#555555" if major else RING, lw=0.5, zorder=1)
        if major and pos > 0:
            c, s_ = math.cos(math.radians(a)), math.sin(math.radians(a))
            x, y = xy(R_KB - 0.036, a)
            ax.text(x, y, f"{pos // 1000} kbp", fontsize=KB_SIZE, color="#333333",
                    ha="right" if c > 0.3 else ("left" if c < -0.3 else "center"),
                    va="top" if s_ > 0.5 else ("bottom" if s_ < -0.5 else "center"))

    # centre: the photo, or (with --photo '') the species name and genome length
    if args.photo:
        im = Image.open(args.photo).convert("RGBA")
        h = PHOTO_H; w = h * im.size[0] / im.size[1]
        ax.imshow(np.asarray(im), extent=(-w / 2, w / 2, -h / 2, h / 2), zorder=3, interpolation="lanczos")
    else:
        genus, _, epithet = args.name.partition(" ")
        col = FOCAL if args.focal else INK
        ax.text(0, 0.15, it(genus), ha="center", va="center", fontsize=12,
                color=col)
        ax.text(0, 0.04, it(epithet), ha="center", va="center", fontsize=12, color=col)
        ax.text(0, -0.09, "Mitochondrial genome", ha="center", va="center", fontsize=8.5, color=MUTED)
        ax.text(0, -0.18, f"{L:,} bp", ha="center", va="center", fontsize=10, fontweight="bold")

    # legend, top right, as in the reference
    lg = fig.add_axes([MAP_W / FIG_W + 0.02, 0.0, 1 - MAP_W / FIG_W - 0.02, 1]); lg.axis("off")
    lg.set_xlim(0, 1); lg.set_ylim(0, 1)
    entries = [(COLORS[k], LEGEND_NAMES[k]) for k in ("PCG", "tRNA", "rRNA", "control region")
               if any(g["Type"] == k for g in genes)]
    entries += [(SKEW_POS, "GC Skew+"), (SKEW_NEG, "GC Skew−"), (GC_COL, "GC Content")]
    y = 0.955
    for col, name in entries:
        lg.add_patch(plt.Rectangle((0.02, y - 0.012), 0.085, 0.024, facecolor=col, lw=0))
        lg.text(0.14, y, name, fontsize=7, va="center")
        y -= 0.036
    save(fig, args.out)


if __name__ == "__main__":
    main()
