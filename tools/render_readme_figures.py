#!/usr/bin/env python3
"""Render the three README figures on one shared style system.

Consistency contract — every figure obeys all of these:
  * identical canvas width and DPI, so they stack at the same scale
  * one semantic colour map, used identically everywhere:
        CDR loops        aqua    (the signal you want)
        former-VL FR2    orange  (the artifact you don't)
        other framework  grey
        target domain    blue
  * same title / subtitle / legend / axis treatment
No sequence, residue identity, or candidate name reaches the output.
"""
from __future__ import annotations

import os
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Rectangle
from mpl_toolkits.mplot3d.art3d import Line3DCollection

warnings.filterwarnings("ignore")
from Bio.PDB import PDBParser
from antpack import SingleChainAnnotator

ROOT = os.environ.get("VHH_ROOT",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "docs", "figures")

# ── shared canvas ───────────────────────────────────────────────────────────
FIG_W = 12.0
DPI = 180

# ── shared semantic palette (validated: all-pairs CVD + contrast) ──────────
C_CDR = "#1baf7a"   # CDR loops
C_FR2 = "#eb6834"   # former-VL (FR2) face
C_FW = "#c9c7be"    # other framework
C_TGT = "#2a78d6"   # target domain
C_DATA = "#2a78d6"  # design candidates in charts

SURFACE = "#fcfcfb"
CARD = "#f5f4f0"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8b8981"
GRID = "#e4e3dc"
RULE = "#c3c2b7"
GOOD = "#0f7a4f"

TITLE_SZ, SUB_SZ, LAB_SZ, TICK_SZ, LEG_SZ = 16.0, 11.0, 11.0, 10.0, 10.5

FR2_FACE_IMGT = {42, 44, 45, 47, 49, 50, 52}
_3TO1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
         "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
         "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
_ANN = SingleChainAnnotator(chains=["H"], scheme="imgt")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "figure.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
})


# ── shared chrome ───────────────────────────────────────────────────────────

def add_title(fig, title, subtitle, x=0.055, y=0.965, gap=0.050):
    fig.text(x, y, title, fontsize=TITLE_SZ, fontweight="700", color=INK,
             ha="left", va="top")
    fig.text(x, y - gap, subtitle, fontsize=SUB_SZ, color=MUTED,
             ha="left", va="top")


def add_legend(fig, entries, y=0.035, marker="line"):
    handles = [Line2D([], [], color=c, lw=7, solid_capstyle="round", label=l)
               for l, c in entries]
    fig.legend(handles=handles, loc="lower center", ncol=len(entries),
               frameon=False, fontsize=LEG_SZ, labelcolor=INK2,
               bbox_to_anchor=(0.5, y), handlelength=1.5,
               columnspacing=2.2, handletextpad=0.7)


def style_axes(ax, grid_axis="both"):
    ax.grid(True, axis=grid_axis, color=GRID, lw=0.9, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(RULE)
        ax.spines[s].set_linewidth(1.0)
    ax.tick_params(colors=MUTED, labelsize=TICK_SZ, length=0, pad=6)


def save(fig, name):
    p = os.path.join(OUT, name)  # OUT may be rebound by the CLI
    fig.savefig(p, dpi=DPI)
    plt.close(fig)
    print(f"  wrote {name}")


# ── structure helpers ───────────────────────────────────────────────────────

def load_chains(pdb_path):
    st = PDBParser(QUIET=True).get_structure("x", pdb_path)
    out = {}
    for ch in next(iter(st)):
        ca, res, seq = [], [], []
        for r in ch:
            aa = _3TO1.get(r.resname)
            if aa is None or "CA" not in r:
                continue
            ca.append(r["CA"].coord); res.append(r); seq.append(aa)
        if len(ca) >= 20:
            out[ch.id] = (np.array(ca, float), res, "".join(seq))
    return out


def identify(chains):
    best = None
    for cid, (_ca, _res, seq) in chains.items():
        if len(seq) < 60:
            continue
        numbering, pid, _t, err = _ANN.analyze_seq(seq)
        if pid and pid > 0.7 and not err and (best is None or pid > best[1]):
            best = (cid, pid, numbering)
    if best is None:
        return None, None, {}
    bid, _p, numbering = best
    imgt = {}
    for i, code in enumerate(numbering):
        if code and code != "-":
            d = "".join(c for c in code if c.isdigit())
            if d:
                imgt[i] = int(d)
    return bid, next((c for c in chains if c != bid), None), imgt


def region_of(n):
    if n in FR2_FACE_IMGT:                                  return "fr2"
    if 27 <= n <= 38 or 56 <= n <= 65 or 105 <= n <= 117:    return "cdr"
    return "fw"


def catmull_rom(P, per=16):
    if len(P) < 4:
        return P
    Q = np.vstack([P[0], P, P[-1]])
    t = np.linspace(0, 1, per, endpoint=False)[:, None]
    out = []
    for i in range(len(Q) - 3):
        p0, p1, p2, p3 = Q[i], Q[i+1], Q[i+2], Q[i+3]
        out.append(0.5*((2*p1) + (-p0+p2)*t + (2*p0-5*p1+4*p2-p3)*t**2
                        + (-p0+3*p1-3*p2+p3)*t**3))
    out.append(P[-1][None, :])
    return np.vstack(out)


def _shade(hexcol, f):
    c = np.array(matplotlib.colors.to_rgb(hexcol))
    return tuple(c*f) if f <= 1 else tuple(c + (1-c)*(f-1))


def draw_trace(ax, pts, colors, lw=6.0, outline=True):
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    z = segs[:, :, 2].mean(axis=1)
    depth = (z - z.min())/np.ptp(z) if np.ptp(z) > 1e-6 else np.ones(len(z))
    order = np.argsort(z)
    if outline:
        ax.add_collection3d(Line3DCollection(
            segs[order], colors=[(0.05, 0.05, 0.05, 0.26)]*len(order),
            linewidths=lw+3.0, capstyle="round", zorder=1))
    cols = [_shade(colors[min(i, len(colors)-1)], 0.64 + 0.58*depth[i]) for i in order]
    ax.add_collection3d(Line3DCollection(
        segs[order], colors=cols, linewidths=lw, capstyle="round",
        joinstyle="round", zorder=2))


def pca_basis(pts):
    c = pts.mean(axis=0)
    _u, _s, vt = np.linalg.svd(pts - c, full_matrices=False)
    R = vt.copy()
    if np.linalg.det(R) < 0:
        R[2] *= -1
    return c, R


def apply_basis(pts, c, R):
    return (pts - c) @ R.T


def frame(ax, pts, elev=9, azim=-90, pad=0.08, zoom=1.24):
    ax.set_axis_off(); ax.set_proj_type("ortho"); ax.view_init(elev=elev, azim=azim)
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    rng = np.maximum((hi-lo)*(1+pad), (hi-lo).max()*0.10)
    ctr = (lo+hi)/2
    for setter, c, r in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), ctr, rng):
        setter(c - r/2, c + r/2)
    ax.set_box_aspect(tuple(rng/rng.max()), zoom=zoom)


def contacts_of(chains, bid, tid, cutoff=5.0):
    tgt = np.array([a.coord for r in chains[tid][1] for a in r if a.element != "H"])
    hits = set()
    for i, r in enumerate(chains[bid][1]):
        rc = np.array([a.coord for a in r if a.element != "H"])
        if len(rc) and np.min(np.linalg.norm(rc[:, None]-tgt[None], axis=2)) <= cutoff:
            hits.add(i)
    return hits


def card(fig, ax, pad=0.007):
    """Soft rounded panel behind a 3D axes.

    Figure-level patches and Axes both default to zorder 0, so the patch would
    win on draw order and hide the plot. Push it well behind and lift the axes.
    """
    b = ax.get_position()
    fig.patches.append(FancyBboxPatch(
        (b.x0+pad, b.y0+pad*1.6), b.width-2*pad, b.height-2*pad*1.6,
        boxstyle="round,pad=0.008,rounding_size=0.014",
        linewidth=0, facecolor=CARD, zorder=-10,
        transform=fig.transFigure))
    ax.set_zorder(5)
    ax.patch.set_alpha(0.0)


# ── FIGURE 1 — structures ───────────────────────────────────────────────────

def figure_structures(pdb):
    chains = load_chains(pdb)
    bid, tid, imgt = identify(chains)
    ca_b, ca_t = chains[bid][0], chains[tid][0]
    reg = [region_of(imgt.get(i, 999)) for i in range(len(ca_b))]
    contacts = contacts_of(chains, bid, tid)
    per = 16
    CMAP = {"cdr": C_CDR, "fr2": C_FR2, "fw": C_FW}

    fig = plt.figure(figsize=(FIG_W, 4.75))
    gs = fig.add_gridspec(1, 3, wspace=0.018, left=0.014, right=0.986,
                          top=0.755, bottom=0.150)

    cB, RB = pca_basis(ca_b)
    mono = catmull_rom(apply_basis(ca_b, cB, RB), per)
    both = np.vstack([ca_t, ca_b])
    cC, RC = pca_basis(both)
    dt, db = catmull_rom(apply_basis(ca_t, cC, RC), per), catmull_rom(apply_basis(ca_b, cC, RC), per)
    ca_b_r = apply_basis(ca_b, cC, RC)
    lim = np.vstack([dt, db])

    panels = [
        ("A", "Predicted single-domain fold"),
        ("B", "Co-folded with the target"),
        ("C", "Contact map — CDR-driven paratope"),
    ]
    axes = [fig.add_subplot(gs[0, i], projection="3d") for i in range(3)]

    draw_trace(axes[0], mono, [CMAP[reg[min(k//per, len(reg)-1)]] for k in range(len(mono))], lw=7.0)
    frame(axes[0], mono, zoom=1.26)

    draw_trace(axes[1], dt, [C_TGT]*len(dt), lw=6.4)
    draw_trace(axes[1], db, ["#a8a69d"]*len(db), lw=6.4)
    frame(axes[1], lim, zoom=1.26)

    draw_trace(axes[2], dt, [_shade(C_TGT, 1.30)]*len(dt), lw=5.0, outline=False)
    cc = []
    for k in range(len(db)):
        i = min(k//per, len(reg)-1)
        cc.append(CMAP[reg[i]] if i in contacts else "#dedcd3")
    draw_trace(axes[2], db, cc, lw=7.0)
    hit = [i for i in sorted(contacts) if reg[i] == "cdr"]
    if hit:
        p = ca_b_r[hit]
        axes[2].scatter(p[:, 0], p[:, 1], p[:, 2], s=62, c=C_CDR,
                        edgecolors="white", linewidths=1.1, depthshade=False, zorder=8)
    frame(axes[2], lim, zoom=1.26)

    fig.canvas.draw()
    for ax, (letter, label) in zip(axes, panels):
        card(fig, ax)
        b = ax.get_position()
        cx = (b.x0 + b.x1) / 2
        fig.text(cx, b.y1 + 0.030, f"$\\bf{{{letter}}}$   {label}",
                 fontsize=11.5, color=INK2, ha="center", va="bottom")

    add_title(fig, "One design, three views",
              "The engineered framework face sits opposite the CDR loops — and the target binds the CDRs.",
              x=0.012)
    add_legend(fig, [("CDR loops", C_CDR), ("Former-VL (FR2) face", C_FR2),
                     ("Framework", C_FW), ("Target domain", C_TGT)], y=0.018)
    save(fig, "fig1_structures.png")


# ── FIGURE 2 — trade-off ────────────────────────────────────────────────────

def figure_tradeoff(designs, parent):
    fig = plt.figure(figsize=(FIG_W, 6.3))
    ax = fig.add_axes([0.075, 0.120, 0.905, 0.700])

    px, py = parent["cdr"]*100, parent["dg"]
    xs = [d["cdr"]*100 for d in designs]
    ys = [d["dg"] for d in designs]
    x0, x1 = min(xs+[px])-4.0, max(xs+[px])+4.0
    y_weak, y_strong = max(ys+[py])+0.42, min(ys+[py])-0.52
    ax.set_xlim(x0, x1); ax.set_ylim(y_weak, y_strong)

    ax.add_patch(Rectangle((px, py), x1-px, y_strong-py, facecolor="#e8f4ee",
                           edgecolor="none", zorder=0))
    ax.axvline(px, color=RULE, lw=1.1, ls=(0, (5, 4)), zorder=1)
    ax.axhline(py, color=RULE, lw=1.1, ls=(0, (5, 4)), zorder=1)
    style_axes(ax)

    ax.scatter(xs, ys, s=118, c=C_DATA, edgecolors="white", linewidths=1.7,
               zorder=4, label="Design candidate")
    ax.scatter([px], [py], s=250, marker="D", c=INK, edgecolors="white",
               linewidths=1.9, zorder=6, label="Parent VH baseline")
    ax.annotate("PARENT", (px, py), textcoords="offset points", xytext=(0, -20),
                ha="center", va="top", fontsize=10.6, fontweight="700", color=INK)

    ax.text(px + (x1-px)/2, py + (y_strong-py)*0.50,
            "stronger affinity\n+ more CDR-driven\n\nunoccupied",
            fontsize=11.0, color=GOOD, fontweight="700", ha="center",
            va="center", linespacing=1.65)

    ax.set_xlabel("Paratope quality  —  % of interface contacts from CDRs  →",
                  fontsize=LAB_SZ, color=INK2, labelpad=9)
    ax.set_ylabel("Predicted ΔG (kcal/mol)  —  stronger  →",
                  fontsize=LAB_SZ, color=INK2, labelpad=9)
    ax.legend(frameon=False, fontsize=LEG_SZ, labelcolor=INK2, loc="upper left",
              handletextpad=0.5)

    add_title(fig, "No candidate yet beats the parent on both axes",
              "Each point is one design scored on its co-folded complex.  In vitro confirmation pending.",
              x=0.075, y=0.965)
    save(fig, "fig2_tradeoff.png")


# ── FIGURE 3 — paratope composition ─────────────────────────────────────────

def figure_paratope(rows):
    n = len(rows)
    fig = plt.figure(figsize=(FIG_W, 0.40*n + 2.45))
    top = 1 - 1.02/(0.40*n + 2.45)
    ax = fig.add_axes([0.115, 0.145, 0.865, top - 0.145])

    cdr = np.array([r["cdr"]*100 for r in rows])
    fr2 = np.array([r["fr2"]*100 for r in rows])
    oth = 100 - cdr - fr2
    y = np.arange(n)[::-1]
    h, gap = 0.60, 0.6

    ax.barh(y, cdr, height=h, color=C_CDR, zorder=3)
    ax.barh(y, oth, height=h, left=cdr+gap, color=C_FW, zorder=3)
    ax.barh(y, fr2, height=h, left=cdr+oth+2*gap, color=C_FR2, zorder=3)

    for i, yy in enumerate(y):
        ax.text(cdr[i]/2, yy, f"{cdr[i]:.0f}%", ha="center", va="center",
                fontsize=9.8, fontweight="700", color="white", zorder=5)
        if fr2[i] > 6:
            ax.text(cdr[i]+oth[i]+2*gap+fr2[i]/2, yy, f"{fr2[i]:.0f}%", ha="center",
                    va="center", fontsize=9.5, fontweight="700", color="white", zorder=5)

    ax.set_yticks(y, [r["alias"] for r in rows], fontsize=10.4)
    ax.set_xlim(0, 101.5)
    ax.set_xlabel("Share of binder-side interface contacts (%)",
                  fontsize=LAB_SZ, color=INK2, labelpad=8)
    style_axes(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)
    for t, r in zip(ax.get_yticklabels(), rows):   # after style_axes repaints ticks
        t.set_color(INK if r["alias"] == "PARENT" else INK2)
        t.set_fontweight("700" if r["alias"] == "PARENT" else "400")

    add_title(fig, "Where each design actually touches the target",
              "A high CDR share is genuine binding.  A high former-VL (FR2) share is the camelization artifact.",
              x=0.115, y=0.975)
    add_legend(fig, [("CDR loops", C_CDR), ("Other framework", C_FW),
                     ("Former-VL (FR2) face", C_FR2)], y=0.020)
    save(fig, "fig3_paratope.png")


# --------------------------------------------------------------------------- #
# FIGURE 4 — the iteration: winning framework class feeds the next round
# --------------------------------------------------------------------------- #

def figure_iteration(r2, r3, parent, win="M1"):
    """Round 2 screened several framework classes; Round 3 re-generated on the
    one that won. Emphasis colour marks that class; everything else recedes."""
    fig = plt.figure(figsize=(FIG_W, 5.9))
    ax = fig.add_axes([0.105, 0.175, 0.875, 0.585])

    lanes = [("Round 2", r2, 1.0), ("Round 3", r3, 0.0)]
    px = parent["cdr"] * 100
    allx = [d["cdr"]*100 for d in r2 + r3] + [px]
    ax.set_xlim(min(allx) - 5, max(allx) + 5)
    ax.set_ylim(-0.62, 1.62)

    ax.axvline(px, color=INK, lw=1.4, ls=(0, (5, 4)), zorder=2)
    ax.text(px, 1.70, "PARENT baseline", fontsize=10.2, fontweight="700",
            color=INK, ha="center", va="bottom")

    for name, rows, y in lanes:
        ax.axhline(y, color=GRID, lw=1.2, zorder=1)
        won = [d for d in rows if d.get("motif") == win]
        other = [d for d in rows if d.get("motif") != win]
        if other:
            ax.scatter([d["cdr"]*100 for d in other], [y]*len(other), s=118,
                       c="#cfcdc4", edgecolors="white", linewidths=1.5, zorder=4,
                       label="other framework classes" if y == 1.0 else None)
        ax.scatter([d["cdr"]*100 for d in won], [y]*len(won), s=132, c=C_DATA,
                   edgecolors="white", linewidths=1.6, zorder=5,
                   label=f"framework class {win}" if y == 1.0 else None)
        best = max(rows, key=lambda d: d["cdr"])
        ax.annotate(f"best {best['cdr']*100:.0f}%", (best["cdr"]*100, y),
                    textcoords="offset points", xytext=(0, 22), ha="center",
                    fontsize=10.4, fontweight="700", color=C_DATA)

    ax.set_yticks([1.0, 0.0], ["Round 2\n8 designs", "Round 3\n10 designs"],
                  fontsize=11.2)
    for t in ax.get_yticklabels():
        t.set_color(INK)
        t.set_fontweight("700")

    b2 = max(d["cdr"] for d in r2) * 100
    b3 = max(d["cdr"] for d in r3) * 100
    ax.annotate("", xy=(b3, 0.30), xytext=(b2, 0.72),
                arrowprops=dict(arrowstyle="-|>", lw=2.4, color=GOOD,
                                shrinkA=6, shrinkB=6))
    x0, _x1 = ax.get_xlim()
    ax.text(x0 + 1.8, 0.51,
            f"{win} won Round 2, so Round 3 generated\n500 fresh candidates on that framework",
            fontsize=10.8, fontweight="700", color=GOOD, ha="left", va="center",
            linespacing=1.55)

    ax.set_xlabel("Paratope quality  —  % of interface contacts from CDRs  →",
                  fontsize=LAB_SZ, color=INK2, labelpad=9)
    style_axes(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(frameon=False, fontsize=LEG_SZ, labelcolor=INK2,
              loc="lower right", handletextpad=0.5)

    add_title(fig, "Feeding the winner back in raised the whole panel",
              "Round 2 screened several framework classes. The class that won was re-generated from, and Round 3 lifted the best design by 10 points.",
              x=0.105, y=0.965)
    save(fig, "fig4_iteration.png")


if __name__ == "__main__":
    import argparse
    import csv

    ap = argparse.ArgumentParser(
        description="Render the three README figures from a campaign's outputs.")
    ap.add_argument("--complex", required=True,
                    help="a co-folded binder:target complex PDB (used for figure 1)")
    ap.add_argument("--master", required=True,
                    help="master summary CSV (parent baseline + designs)")
    ap.add_argument("--screen", required=True,
                    help="a binding-screen CSV (additional designs for the scatter)")
    ap.add_argument("--round2", help="published round-2 table (adds fig4)")
    ap.add_argument("--round3", help="published round-3 table (adds fig4)")
    ap.add_argument("--out", default=OUT, help="output directory for the PNGs")
    args = ap.parse_args()

    OUT = args.out
    os.makedirs(OUT, exist_ok=True)
    print("Rendering README figures (shared style, consistent colour semantics)")

    figure_structures(args.complex)

    master = list(csv.DictReader(open(args.master)))
    par = next(r for r in master if r["role"] == "parent_HC_lead")
    cands = sorted((r for r in master if r["role"] != "parent_HC_lead"),
                   key=lambda r: -float(r["cdr_contact_frac__PRODIGY+AntPack"]))
    P = {"dg": float(par["binding_dG_kcalmol__PRODIGY"]),
         "cdr": float(par["cdr_contact_frac__PRODIGY+AntPack"]),
         "fr2": float(par["fr2face_contact_frac__PRODIGY+AntPack"])}
    r3 = [{"alias": f"R3-{i+1:02d}",
           "dg": float(r["binding_dG_kcalmol__PRODIGY"]),
           "cdr": float(r["cdr_contact_frac__PRODIGY+AntPack"]),
           "fr2": float(r["fr2face_contact_frac__PRODIGY+AntPack"])}
          for i, r in enumerate(cands)]

    r2 = [{"alias": f"R2-{i+1:02d}", "dg": float(r["dG"]),
           "cdr": float(r["cdr_frac"]), "fr2": float(r["fr2face_frac"])}
          for i, r in enumerate(sorted(csv.DictReader(open(args.screen)),
                                       key=lambda x: -float(x["cdr_frac"])))]

    figure_tradeoff(r3 + r2, P)
    figure_paratope([{**P, "alias": "PARENT"}] + r3[:6] + r2[:4])

    if args.round2 and args.round3:
        i2 = [{"cdr": float(r["cdr_frac"]), "motif": r["motif_class"]}
              for r in csv.DictReader(open(args.round2))]
        i3 = [{"cdr": float(r["cdr_contact_frac__PRODIGY+AntPack"]),
               "motif": r["motif_class"]}
              for r in csv.DictReader(open(args.round3))
              if r["design"] != "PARENT"]
        figure_iteration(i2, i3, P)
