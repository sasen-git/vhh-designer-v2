#!/usr/bin/env python3
"""Render the three explainer schematics used at the top of the README.

All original artwork, drawn on the shared style system in figure_style.py so
they match the results figures. Nothing here is derived from published or
third-party material.

    python tools/render_schematics.py [--out docs/figures]
"""
from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figure_style import (  # noqa: E402
    FIG_W, DPI, C_CDR, C_FR2, C_FW, C_TGT, SURFACE, CARD, INK, INK2, MUTED,
    RULE, GOOD, LEG_SZ, apply_rc, add_title, add_legend, shade,
)

apply_rc()
DANGER = "#d03b3b"


# ── primitives ──────────────────────────────────────────────────────────────

def domain(ax, x, y, w, h, label, face, edge=None, fs=11, tc="white", r=0.030,
           lw=1.6, alpha=1.0, ls="solid"):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
        facecolor=face, edgecolor=edge or shade(face, 0.72),
        linewidth=lw, alpha=alpha, linestyle=ls, zorder=3))
    if label:
        ax.text(x + w/2, y + h/2, label, ha="center", va="center",
                fontsize=fs, fontweight="700", color=tc, zorder=4)


def loops(ax, x, y, w, color=C_CDR, n=3, amp=0.055, lw=4.2):
    """Three CDR loops sitting on the top edge of a domain."""
    import numpy as np
    step = w / n
    for i in range(n):
        cx = x + step*(i + 0.5)
        t = np.linspace(0, np.pi, 40)
        ax.plot(cx - step*0.30*np.cos(t), y + amp*np.sin(t),
                color=color, lw=lw, solid_capstyle="round", zorder=5)


def arrow(ax, x0, y0, x1, y1, color=None, lw=2.2, ms=14):
    ax.add_patch(FancyArrowPatch(
        (x0, y0), (x1, y1), arrowstyle=f"-|>,head_width=0.16,head_length=0.26",
        mutation_scale=ms, linewidth=lw, color=color or RULE,
        shrinkA=0, shrinkB=0, zorder=6))


def caption(ax, x, y, head, body, color=INK, w=None):
    ax.text(x, y, head, ha="center", va="top", fontsize=11.4,
            fontweight="700", color=color, zorder=6)
    ax.text(x, y - 0.062, body, ha="center", va="top", fontsize=10.2,
            color=INK2, zorder=6, linespacing=1.5)


def stage_card(ax, x, y, w, h):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0,rounding_size=0.022",
        facecolor=CARD, edgecolor="none", zorder=0))


def blank(fig, rect=(0.0, 0.0, 1.0, 1.0)):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_axis_off()
    return ax


def save(fig, out, name):
    p = os.path.join(out, name)
    fig.savefig(p, dpi=DPI)
    plt.close(fig)
    print(f"  wrote {name}")


# ── 1. why the conversion is hard ───────────────────────────────────────────

def schematic_conversion(out):
    fig = plt.figure(figsize=(FIG_W, 5.05))
    ax = blank(fig, (0.0, 0.075, 1.0, 0.755))

    # computed grid: three equal cards with equal gaps, all inside the canvas
    M, GAP = 0.020, 0.052
    CW = (1 - 2*M - 2*GAP) / 3
    CX = [M + i*(CW + GAP) for i in range(3)]
    CY, CH = 0.150, 0.760                      # card box
    W, H = 0.105, 0.270                        # a domain box
    Y = 0.480                                  # domain baseline
    MID = Y + H/2

    for x in CX:
        stage_card(ax, x, CY, CW, CH)

    # ── stage 1: paired VH:VL — two domains, face buried between them ──
    c = CX[0] + CW/2
    xh, xl = c - W - 0.004, c + 0.004
    domain(ax, xh, Y, W, H, "VH", C_FW, tc=INK2)
    domain(ax, xl, Y, W, H, "VL", shade(C_TGT, 1.42), tc=INK2)
    loops(ax, xh, Y + H, W)
    ax.plot([c]*2, [Y + 0.018, Y + H - 0.018], color=C_FR2, lw=5.0,
            solid_capstyle="round", zorder=6)
    caption(ax, c, 0.415, "Paired VH:VL",
            "VL buries ~800 Å² of the VH framework.\nThe domain is stable only because\nof that partner.")

    # ── stage 2: orphaned VH — the face is now solvent-exposed ──
    c = CX[1] + CW/2
    xh = c - W/2 - 0.030
    domain(ax, xh, Y, W, H, "VH", C_FW, tc=INK2)
    loops(ax, xh, Y + H, W)
    fx = xh + W
    ax.plot([fx]*2, [Y + 0.018, Y + H - 0.018], color=C_FR2, lw=5.0,
            solid_capstyle="round", zorder=6)
    for dy in (0.062, 0.135, 0.208):
        ax.plot([fx + 0.014, fx + 0.042], [Y + dy, Y + dy], color=C_FR2,
                lw=2.0, alpha=0.5, solid_capstyle="round", zorder=6)
    ax.text(fx + 0.052, Y + H/2, "exposed\nhydrophobic\nface", ha="left",
            va="center", fontsize=9.4, color=C_FR2, fontweight="700",
            linespacing=1.45, zorder=6)
    caption(ax, CX[1] + CW/2, 0.415, "Remove VL  →  it breaks",
            "That face is now solvent-exposed:\naggregation, misfolding,\nloss of function.", color=DANGER)

    # ── stage 3: camelized VHH — face rebuilt as polar ──
    c = CX[2] + CW/2
    xh = c - W/2 - 0.048
    domain(ax, xh, Y, W, H, "VHH", C_FW, tc=INK2, fs=10.5)
    loops(ax, xh, Y + H, W)
    fx = xh + W
    ax.plot([fx]*2, [Y + 0.018, Y + H - 0.018], color=C_CDR, lw=5.0,
            solid_capstyle="round", zorder=6)
    for dy, lab in zip((0.222, 0.156, 0.090, 0.024),
                       ("42 V→F/Y", "49 G→E", "50 L→R", "52 W→G/L")):
        ax.add_patch(Circle((fx, Y + dy + 0.012), 0.0105, facecolor=C_CDR,
                            edgecolor="white", lw=1.2, zorder=7))
        ax.text(fx + 0.020, Y + dy + 0.012, lab, ha="left", va="center",
                fontsize=9.2, color=INK2, fontweight="600", zorder=6)
    caption(ax, CX[2] + CW/2, 0.415, "Camelize  →  it stands alone",
            "Four hallmark substitutions rebuild the\nface as polar. CDRs, and so specificity,\nare untouched.", color=GOOD)

    for i in range(2):
        gx = CX[i] + CW
        arrow(ax, gx + 0.008, MID, gx + GAP - 0.008, MID)

    add_title(fig, "Why VH → VHH conversion is hard",
              "A conventional VH was never meant to work alone. Camelization rebuilds the face the light chain used to cover.",
              x=0.026)
    add_legend(fig, [("CDR loops — preserved", C_CDR),
                     ("Former-VL (FR2) face", C_FR2),
                     ("Framework", C_FW)], y=0.022)
    save(fig, out, "schematic_conversion.png")


# ── 2. antibody formats ─────────────────────────────────────────────────────

def schematic_formats(out):
    """Chains drawn as aligned columns; the V-domain row is common to all three,
    which is the point — the binding site is the same, the scaffold around it
    is what shrinks."""
    fig = plt.figure(figsize=(FIG_W, 5.05))
    ax = blank(fig, (0.0, 0.075, 1.0, 0.755))

    M, GAP = 0.020, 0.052
    CW = (1 - 2*M - 2*GAP) / 3
    CX = [M + i*(CW + GAP) for i in range(3)]
    for x in CX:
        stage_card(ax, x, 0.240, CW, 0.680)

    dw, dh, colgap = 0.050, 0.098, 0.009
    ROW = {"V": 0.740, "C1": 0.618, "C2": 0.496, "C3": 0.374}
    LIGHT = shade(C_TGT, 1.42)

    def cols(centre, n):
        span = n*dw + (n-1)*colgap
        return [centre - span/2 + i*(dw + colgap) for i in range(n)]

    def stem(x_from, x_to, y0, y1):
        ax.plot([x_from, x_to], [y0, y1], color=shade(C_FW, 0.80), lw=2.0,
                zorder=1, solid_capstyle="round")

    # ── conventional IgG: light chain (VL-CL) + heavy chain (VH-CH1-CH2-CH3) ──
    c = CX[0] + CW/2
    L0, H0, H1, L1 = cols(c, 4)
    for x, lab in ((L0, "VL"), (L1, "VL")):
        domain(ax, x, ROW["V"], dw, dh, lab, LIGHT, tc=INK2, fs=9.4)
        domain(ax, x, ROW["C1"], dw, dh, "CL", LIGHT, tc=INK2, fs=9.4)
    for x in (H0, H1):
        domain(ax, x, ROW["V"], dw, dh, "VH", C_FW, tc=INK2, fs=9.4)
        loops(ax, x, ROW["V"] + dh, dw, amp=0.034, lw=3.2)
        domain(ax, x, ROW["C1"], dw, dh, "CH1", C_FW, tc=INK2, fs=9.0)
        domain(ax, x, ROW["C2"], dw, dh, "CH2", C_FW, tc=INK2, fs=9.0)
        domain(ax, x, ROW["C3"], dw, dh, "CH3", C_FW, tc=INK2, fs=9.0)
        stem(x + dw/2, x + dw/2, ROW["C1"], ROW["C2"] + dh)
    for xl, xh in ((L0, H0), (L1, H1)):
        stem(xl + dw/2, xh + dw/2, ROW["C1"] + dh/2, ROW["C1"] + dh/2)

    # ── camelid heavy-chain antibody: no light chain, no CH1 ──
    c = CX[1] + CW/2
    for x in cols(c, 2):
        domain(ax, x, ROW["V"], dw, dh, "VHH", C_FW, tc=INK2, fs=8.8)
        loops(ax, x, ROW["V"] + dh, dw, amp=0.034, lw=3.2)
        domain(ax, x, ROW["C2"], dw, dh, "CH2", C_FW, tc=INK2, fs=9.0)
        domain(ax, x, ROW["C3"], dw, dh, "CH3", C_FW, tc=INK2, fs=9.0)
        stem(x + dw/2, x + dw/2, ROW["V"], ROW["C2"] + dh)
    ax.text(c, ROW["C1"] + dh/2, "no CH1, no light chain", ha="center",
            va="center", fontsize=9.4, color=MUTED, style="italic", zorder=6,
            bbox=dict(facecolor=CARD, edgecolor="none", pad=3.0))

    # ── the VHH alone ──
    c = CX[2] + CW/2
    domain(ax, c - dw/2, ROW["V"], dw, dh, "VHH", C_FW, tc=INK2, fs=9.4)
    loops(ax, c - dw/2, ROW["V"] + dh, dw, amp=0.034, lw=3.2)
    ax.text(c, ROW["C2"] + dh/2, "that is the\nwhole molecule", ha="center",
            va="center", fontsize=9.8, color=MUTED, style="italic",
            linespacing=1.5, zorder=6)

    meta = [("Conventional IgG", "~150 kDa", "two chains, four variable domains"),
            ("Camelid heavy-chain antibody", "~90 kDa", "one chain type, binding site intact"),
            ("VHH / nanobody", "~15 kDa", "a tenth the mass, same binding site")]
    for x, (name, mass, note) in zip(CX, meta):
        cx = x + CW/2
        ax.text(cx, 0.212, name, ha="center", va="top", fontsize=11.4,
                fontweight="700", color=INK)
        ax.text(cx, 0.148, mass, ha="center", va="top", fontsize=13.0,
                fontweight="800", color=C_TGT)
        ax.text(cx, 0.078, note, ha="center", va="top", fontsize=10.0, color=INK2)

    add_title(fig, "Three formats, one binding site",
              "A VHH is not a fragment of something larger — it is a complete antigen-binding domain at a tenth the mass.",
              x=0.026)
    add_legend(fig, [("CDR loops", C_CDR), ("Heavy-chain domains", C_FW),
                     ("Light chain", shade(C_TGT, 1.45))], y=0.022)
    save(fig, out, "schematic_formats.png")


# ── 3. domain anatomy ───────────────────────────────────────────────────────

def schematic_anatomy(out):
    """Linear domain map plus a zoom callout on FR2.

    The hallmark positions 42/49/50/52 all sit inside FR2, which is 17 of 128
    positions — far too narrow to label in place. Expanding it into a callout
    is the only way to show them legibly.
    """
    fig = plt.figure(figsize=(FIG_W, 5.15))
    ax = blank(fig, (0.0, 0.075, 1.0, 0.745))

    segs = [("FR1", 1, 26, C_FW), ("CDR1", 27, 38, C_CDR), ("FR2", 39, 55, C_FW),
            ("CDR2", 56, 65, C_CDR), ("FR3", 66, 104, C_FW),
            ("CDR3", 105, 117, C_CDR), ("FR4", 118, 128, C_FW)]
    total = 128.0
    X0, XW, Y, H = 0.030, 0.940, 0.780, 0.150

    for name, lo, hi, col in segs:
        x = X0 + XW*(lo - 1)/total
        w = XW*(hi - lo + 1)/total
        domain(ax, x, Y, w, H, "", col, r=0.012, lw=1.3)
        ax.text(x + w/2, Y + H/2, name, ha="center", va="center", fontsize=10.6,
                fontweight="700", color="white" if col == C_CDR else INK2, zorder=5)
        ax.text(x + w/2, Y - 0.040, f"{lo}\u2013{hi}", ha="center", va="top",
                fontsize=9.0, color=MUTED, zorder=5)

    # mark FR2 as the region that carries the face
    f_lo, f_hi = 39, 55
    fx0 = X0 + XW*(f_lo - 1)/total
    fx1 = X0 + XW*f_hi/total
    ax.add_patch(FancyBboxPatch(
        (fx0, Y - 0.012), fx1 - fx0, H + 0.024,
        boxstyle="round,pad=0,rounding_size=0.012", facecolor="none",
        edgecolor=C_FR2, linewidth=2.4, zorder=8))

    # zoom callout down to the expanded panel
    PX0, PX1, PY, PH = 0.135, 0.865, 0.170, 0.330
    ax.add_patch(FancyBboxPatch(
        (PX0, PY), PX1 - PX0, PH, boxstyle="round,pad=0,rounding_size=0.020",
        facecolor=CARD, edgecolor="none", zorder=0))
    for xa, xb in ((fx0, PX0), (fx1, PX1)):
        ax.plot([xa, xb], [Y - 0.090, PY + PH], color=C_FR2, lw=1.3,
                alpha=0.55, ls=(0, (4, 3)), zorder=1)

    ax.text((PX0 + PX1)/2, PY + PH - 0.038,
            "FR2 expanded \u2014 the hallmark tetrad that replaces the light-chain interface",
            ha="center", va="top", fontsize=10.8, fontweight="700", color=C_FR2)

    hall = [(42, "V \u2192 F/Y", "fills the gap VL left"),
            (49, "G \u2192 E", "restores solubility"),
            (50, "L \u2192 R", "removes VL dependency"),
            (52, "W \u2192 G/L", "repacks against CDR3")]
    n = len(hall)
    inner, cgap = PX1 - PX0 - 0.070, 0.020
    cw = (inner - (n - 1)*cgap)/n
    for i, (pos, sub, why) in enumerate(hall):
        cx = PX0 + 0.035 + i*(cw + cgap)
        ax.add_patch(FancyBboxPatch(
            (cx, PY + 0.045), cw, 0.175,
            boxstyle="round,pad=0,rounding_size=0.018", facecolor=SURFACE,
            edgecolor=shade(C_FR2, 1.55), linewidth=1.5, zorder=3))
        ax.text(cx + cw/2, PY + 0.180, f"IMGT {pos}", ha="center", va="center",
                fontsize=9.4, color=MUTED, fontweight="700", zorder=5)
        ax.text(cx + cw/2, PY + 0.132, sub, ha="center", va="center",
                fontsize=14.5, color=C_FR2, fontweight="800", zorder=5)
        ax.text(cx + cw/2, PY + 0.078, why, ha="center", va="center",
                fontsize=9.6, color=INK2, zorder=5)

    add_title(fig, "Anatomy of the domain",
              "IMGT coordinates for a VHH. Specificity lives in the loops; solo stability lives in the face \u2014 and only the face is edited.",
              x=0.030)
    add_legend(fig, [("CDR loops \u2014 never modified", C_CDR),
                     ("Framework \u2014 the design space", C_FW),
                     ("FR2 / former-VL face", C_FR2)], y=0.022)
    save(fig, out, "schematic_anatomy.png")


if __name__ == "__main__":
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(here, "docs", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    print("Rendering README schematics (original artwork, shared style)")
    schematic_conversion(a.out)
    schematic_formats(a.out)
    schematic_anatomy(a.out)
