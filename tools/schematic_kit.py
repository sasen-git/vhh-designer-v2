"""Illustration primitives for the README explainer schematics.

Visual language follows the reference figure suite: bold navy outlines, real
Y-shaped antibody geometry, pill badges, tinted callout cards, check bullets.

Everything is drawn in a 1920x1080 coordinate space with equal aspect, so
circles are circles and coordinates read like a design file.

Colour note: the reference suite paints CDR loops orange. This kit does not.
Across this repository orange means the former-VL (FR2) face and aqua means
CDR loops — the results figures depend on that, so the semantic pair is held
fixed and only the structural colours are borrowed.
"""
from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Polygon
from matplotlib.transforms import Affine2D

# ── canvas ──────────────────────────────────────────────────────────────────
VW, VH = 1920.0, 1080.0

# ── structural palette (from the reference suite) ───────────────────────────
NAVY = "#122033"     # outlines, dark pills, headings
BLUE = "#2f72d6"     # heavy-chain variable domains, primary accent
BLUE_D = "#173b67"   # constant domains
BLUE_L = "#78a9ea"
MINT = "#73ceb1"     # light chain VL
MINT_D = "#5c8f7c"   # light chain CL
PURPLE = "#6557c5"   # VHH body
PURPLE_L = "#8d83df"
GOLD = "#eab64d"     # hinge disulfide
GREEN = "#18a779"    # affirmative / check marks
RED = "#d64d4d"
GREY = "#667085"     # muted body text
DIV = "#dce2ea"
PAPER = "#fbfcfe"    # page background

# tints
T_BLUE, T_ORANGE, T_GREEN, T_PURPLE = "#eaf2fd", "#fff1ea", "#eaf8f3", "#f0eefc"

# ── semantic pair — held fixed across every figure in the repo ──────────────
C_CDR = "#1baf7a"
C_FR2 = "#eb6834"

FONT = "DejaVu Sans"
FIG_W_IN = 12.0


def fs(units):
    """Canvas units -> points.

    Geometry is drawn in a 1920-unit space but matplotlib font sizes are in
    points, so type must be converted or it renders wildly oversized.
    """
    return units * (FIG_W_IN * 72.0) / VW


def canvas(height_units=VH):
    """A figure whose data coordinates are 1920 x height_units, equal aspect."""
    fig = plt.figure(figsize=(FIG_W_IN, FIG_W_IN * height_units / VW))
    fig.patch.set_facecolor(PAPER)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, VW)
    ax.set_ylim(0, height_units)
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.invert_yaxis()          # y grows downward, like a design tool
    return fig, ax


def title(ax, x, y, head, sub):
    ax.text(x, y, head, fontsize=fs(46), fontweight="800", color=NAVY,
            ha="left", va="top", family=FONT)
    ax.text(x, y + 58, sub, fontsize=fs(23), color=GREY, ha="left", va="top",
            family=FONT)


def rrect(ax, x, y, w, h, fill, r=14, ec=NAVY, lw=3.0, z=3, angle=0.0,
          around=None, alpha=1.0):
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle=f"round,pad=0,rounding_size={r}",
                       facecolor=fill, edgecolor=ec, linewidth=lw,
                       zorder=z, alpha=alpha)
    if angle:
        cx, cy = around or (x + w/2, y + h/2)
        p.set_transform(Affine2D().rotate_deg_around(cx, cy, angle) + ax.transData)
    ax.add_patch(p)
    return p


def domain(ax, x, y, w, h, label, fill, angle=0.0, fsz=22, tc="white", r=14,
           lw=3.0, z=4):
    rrect(ax, x, y, w, h, fill, r=r, lw=lw, z=z, angle=angle)
    if label:
        cx, cy = x + w/2, y + h/2
        t = ax.text(cx, cy, label, ha="center", va="center", fontsize=fs(fsz),
                    fontweight="700", color=tc, zorder=z + 1, family=FONT)
        if angle:
            t.set_rotation(-angle)
            t.set_rotation_mode("anchor")


def pill(ax, cx, cy, text, fill, tc="white", fsz=21, padx=26, pady=15,
         weight="700", spacing=0, z=6):
    t = ax.text(cx, cy, text, ha="center", va="center", fontsize=fs(fsz),
                fontweight=weight, color=tc, zorder=z + 1, family=FONT)
    if spacing:
        t.set_fontproperties(t.get_fontproperties())
    t.set_bbox(dict(boxstyle=f"round,pad=0.55,rounding_size=0.9",
                    facecolor=fill, edgecolor="none"))
    return t


def step_badge(ax, cx, cy, n, fill, rr=23):
    ax.add_patch(Circle((cx, cy), rr, facecolor=fill, edgecolor="none", zorder=6))
    ax.text(cx, cy, n, ha="center", va="center", fontsize=fs(22),
            fontweight="800", color="white", zorder=7, family=FONT)


def check(ax, x, y, head, sub=None, rr=13):
    ax.add_patch(Circle((x + rr, y), rr, facecolor=GREEN, edgecolor="none", zorder=5))
    ax.plot([x + rr - 6, x + rr - 1.5, x + rr + 6.5], [y, y + 5, y - 6],
            color="white", lw=2.6, solid_capstyle="round",
            solid_joinstyle="round", zorder=6)
    ax.text(x + 2*rr + 14, y - (7 if sub else 0), head, ha="left",
            va="center", fontsize=fs(24), fontweight="700", color=NAVY,
            zorder=5, family=FONT)
    if sub:
        ax.text(x + 2*rr + 14, y + 22, sub, ha="left", va="center",
                fontsize=fs(20), color=GREY, zorder=5, family=FONT)


def tinted_card(ax, x, y, w, h, tint, r=18):
    rrect(ax, x, y, w, h, tint, r=r, ec="none", lw=0, z=1)


def wave(ax, cx, cy, w, color="#ffffff", lw=5, alpha=0.55):
    t = np.linspace(0, 1, 60)
    ax.plot(cx - w/2 + w*t, cy + 5*np.sin(2*np.pi*t*1.5), color=color, lw=lw,
            alpha=alpha, solid_capstyle="round", zorder=6)


def vhh_blob(ax, cx, cy, w, h, label="VHH", loops_on=True, fsz=42):
    """The autonomous VHH: an organic capsule with CDR loops over the top."""
    rrect(ax, cx - w/2, cy - h/2, w, h, PURPLE, r=w*0.46, lw=3.4, z=4)
    for dy in (-h*0.16, h*0.14):
        wave(ax, cx, cy + dy, w*0.62)
    ax.text(cx, cy + h*0.02, label, ha="center", va="center", fontsize=fs(fsz),
            fontweight="800", color="white", zorder=7, family=FONT)
    if loops_on:
        top = cy - h/2
        for i, (dx, r_, lw_) in enumerate(((-w*0.26, w*0.15, 11),
                                           (0.0, w*0.19, 11),
                                           (w*0.27, w*0.16, 11))):
            th = np.linspace(np.pi, 2*np.pi, 40)
            ax.plot(cx + dx + r_*np.cos(th), top + 6 + r_*0.92*np.sin(th),
                    color=C_CDR, lw=lw_, solid_capstyle="round", zorder=3)


def igg(ax, cx, cy, s=1.0, light=True, body=BLUE, const=BLUE_D,
        lfill=MINT, lconst=MINT_D, vlabel=("VH", "VL"), loops=True):
    """A Y-shaped antibody. `light=False` gives a camelid heavy-chain antibody."""
    dw, dh, r = 62*s, 74*s, 13*s
    ang = 27.0
    arm_dx, arm_dy = 108*s, 98*s

    for side in (-1, 1):
        a = -ang*side
        ix = cx + side*arm_dx - dw/2
        iy = cy - arm_dy - dh
        # inner column: V domain over CH1 (CH1 only exists with a light chain)
        domain(ax, ix, iy, dw, dh, vlabel[0], body, angle=a, fsz=18*s, r=r,
               lw=3.0*s, z=5)
        if light:
            domain(ax, ix, iy + dh + 4*s, dw, dh, "CH1", body, angle=a,
                   fsz=16*s, r=r, lw=3.0*s, z=4)
            ox = ix + side*(dw + 5*s)   # light chain outboard
            domain(ax, ox, iy, dw, dh, vlabel[1], lfill, angle=a, fsz=18*s,
                   r=r, lw=3.0*s, z=5)
            domain(ax, ox, iy + dh + 4*s, dw, dh, "CL", lconst, angle=a,
                   fsz=17*s, r=r, lw=3.0*s, z=4)
        if loops:
            th = np.linspace(np.pi, 2*np.pi, 40)
            for k in (-0.26, 0.0, 0.26):
                px = ix + dw/2 + k*dw
                py = iy - 2*s
                pts = np.stack([px + 0.17*dw*np.cos(th),
                                py + 0.20*dh*np.sin(th)], axis=1)
                rot = Affine2D().rotate_deg_around(ix + dw/2, iy + dh/2, a)
                pts = rot.transform(pts)
                ax.plot(pts[:, 0], pts[:, 1], color=C_CDR, lw=7*s,
                        solid_capstyle="round", zorder=6)
        # arm connector down to the stem
        elbow_x = ix + dw/2 + side*10*s
        arm_foot = iy + (2 if light else 1)*dh   # no CH1 without a light chain
        ax.plot([elbow_x, cx + side*22*s], [arm_foot, cy + 14*s],
                color=body if light else const, lw=15*s,
                solid_capstyle="round", zorder=2)

    # hinge
    ax.plot([cx - 26*s, cx + 26*s], [cy + 12*s, cy + 12*s], color=GOLD,
            lw=8*s, solid_capstyle="round", zorder=7)
    # stem
    for side in (-1, 1):
        sx = cx + side*4*s - (0 if side < 0 else 0) - (dw if side < 0 else 0)
        for j in range(2):
            domain(ax, sx, cy + 36*s + j*(dh + 5*s), dw, dh,
                   f"CH{j+2}", const, fsz=17*s, r=r, lw=3.0*s, z=4)


def flowbox(ax, x, y, w, h, head, lines=(), accent=BLUE, tint="#ffffff",
            dashed=False, head_units=23, line_units=18):
    """A pipeline stage: tinted card, coloured accent stripe, head + detail."""
    rrect(ax, x, y, w, h, tint, r=16, ec=accent if dashed else NAVY,
          lw=2.6, z=3, alpha=1.0)
    if dashed:
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0,rounding_size=16",
            facecolor="none", edgecolor=accent, linewidth=2.6,
            linestyle=(0, (6, 4)), zorder=4))
    else:
        rrect(ax, x, y, 9, h, accent, r=4, ec="none", lw=0, z=4)
    ax.text(x + 26, y + 34, head, fontsize=fs(head_units), fontweight="700",
            color=NAVY, ha="left", va="center", family=FONT)
    for i, ln in enumerate(lines):
        ax.text(x + 26, y + 64 + i*26, ln, fontsize=fs(line_units), color=GREY,
                ha="left", va="center", family=FONT)


def chev(ax, x0, x1, y, color=None, lw=4.0):
    """A short connector arrow between two stages."""
    ax.add_patch(FancyArrowPatch(
        (x0, y), (x1, y), arrowstyle="-|>,head_width=0.34,head_length=0.52",
        mutation_scale=17, linewidth=lw, color=color or "#b9c2cf",
        shrinkA=0, shrinkB=0, zorder=2))


def lane_tag(ax, x, y, text, fill, tc="white"):
    pill(ax, x, y, text, fill, tc=tc, fsz=17)


def feedback_path(ax, pts, color, lw=5.0, head=16):
    """Polyline with an arrowhead on the final segment."""
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.plot(xs[:-1], ys[:-1], color=color, lw=lw, solid_capstyle="round",
            solid_joinstyle="round", zorder=3)
    ax.add_patch(FancyArrowPatch(
        pts[-2], pts[-1], arrowstyle="-|>,head_width=0.40,head_length=0.55",
        mutation_scale=head, linewidth=lw, color=color, shrinkA=0, shrinkB=0,
        zorder=3))
