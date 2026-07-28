"""Shared style tokens for every figure in the README.

Single source of truth. Both render scripts import from here so the colour
semantics cannot drift apart again — an earlier revision had orange meaning
"CDR loops" in one figure and "former-VL FR2 face" in another.

Semantic colour map, used identically in every figure:
    CDR loops        aqua    the signal you want
    former-VL FR2    orange  the artifact you don't
    other framework  grey    recessive neutral, always directly labelled
    target / data    blue

The three chromatic colours pass all-pairs colour-vision and normal-vision
separation on the light surface.
"""
from __future__ import annotations

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ── canvas ──────────────────────────────────────────────────────────────────
FIG_W = 12.0
DPI = 180

# ── semantic palette ────────────────────────────────────────────────────────
C_CDR = "#1baf7a"    # CDR loops
C_FR2 = "#eb6834"    # former-VL (FR2) face
C_FW = "#c9c7be"     # other framework
C_TGT = "#2a78d6"    # target domain
C_DATA = "#2a78d6"   # design candidates in charts

# ── chrome ──────────────────────────────────────────────────────────────────
SURFACE = "#fcfcfb"
CARD = "#f5f4f0"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8b8981"
GRID = "#e4e3dc"
RULE = "#c3c2b7"
GOOD = "#0f7a4f"

TITLE_SZ, SUB_SZ, LAB_SZ, TICK_SZ, LEG_SZ = 16.0, 11.0, 11.0, 10.0, 10.5


def apply_rc():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "figure.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
    })


def add_title(fig, title, subtitle, x=0.055, y=0.965, gap=0.050):
    fig.text(x, y, title, fontsize=TITLE_SZ, fontweight="700", color=INK,
             ha="left", va="top")
    fig.text(x, y - gap, subtitle, fontsize=SUB_SZ, color=MUTED,
             ha="left", va="top")


def add_legend(fig, entries, y=0.035):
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


def shade(hexcol, f):
    """f<1 darkens, f>1 lightens toward white."""
    import numpy as np
    c = np.array(matplotlib.colors.to_rgb(hexcol))
    return tuple(c * f) if f <= 1 else tuple(c + (1 - c) * (f - 1))
