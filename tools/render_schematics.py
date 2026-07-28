#!/usr/bin/env python3
"""Render the three explainer schematics used at the top of the README.

All original artwork. Figures 1 and 2 follow the reference figure suite's
visual language (Y-shaped antibody geometry, bold navy outlines, pill badges,
tinted callout cards, check bullets). Figure 3 keeps the flat linear-map style.

Colour semantics are held fixed across the whole repository:
    aqua   CDR loops
    orange former-VL (FR2) face
so these figures never contradict the results figures.

    python tools/render_schematics.py [--out docs/figures]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from schematic_kit import (  # noqa: E402
    VW, NAVY, BLUE, BLUE_D, MINT, MINT_D, PURPLE, PURPLE_L, GOLD, GREEN, RED,
    GREY, DIV, T_BLUE, T_ORANGE, T_GREEN, T_PURPLE, C_CDR, C_FR2, FONT,
    canvas, title, rrect, domain, pill, step_badge, check, tinted_card,
    vhh_blob, igg, fs, flowbox, chev, lane_tag, feedback_path,
)
from figure_style import (  # noqa: E402
    DPI, C_FW, INK2, MUTED, CARD, SURFACE, apply_rc, add_title, add_legend,
    shade,
)


def save(fig, out, name):
    p = os.path.join(out, name)
    fig.savefig(p, dpi=DPI, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"  wrote {name}")


# ── 1. VH → VHH conversion ──────────────────────────────────────────────────

def schematic_conversion(out):
    fig, ax = canvas(1080)
    title(ax, 84, 58, "From paired VH–VL to an autonomous VHH",
          "A constrained framework conversion preserves the binding loops while redesigning the exposed light-chain interface.")

    COL = [96, 700, 1330]
    for x, (n, head, sub, col) in zip(COL, [
            ("01", "Conventional antibody", "VH–VL pairing required", NAVY),
            ("02", "VHH-Designer conversion", "Bounded, context-aware edits", BLUE),
            ("03", "Nanobody (VHH)", "Single domain · no VL needed", PURPLE)]):
        pill(ax, x + 30, 238, n, col, fsz=20)
        ax.text(x + 78, 231, head, fontsize=fs(32), fontweight="800", color=NAVY,
                ha="left", va="center", family=FONT)
        ax.text(x + 78, 272, sub, fontsize=fs(21), color=GREY, ha="left",
                va="center", family=FONT)

    # ── 01: the conventional antibody ──
    igg(ax, COL[0] + 250, 570, s=1.0)
    ax.add_patch(FancyArrowPatch((COL[0] + 34, 350), (COL[0] + 116, 422),
                                 arrowstyle="-|>,head_width=0.30,head_length=0.45",
                                 mutation_scale=22, linewidth=3.0, color=C_FR2,
                                 linestyle=(0, (5, 3)), shrinkA=0, shrinkB=0,
                                 zorder=9))
    ax.text(COL[0] + 18, 332, "VH–VL interface", fontsize=fs(23),
            fontweight="800", color=C_FR2, ha="left", va="center", family=FONT)
    ax.text(COL[0] + 18, 362, "~800 Å² buried surface", fontsize=fs(20),
            color=GREY, ha="left", va="center", family=FONT)

    pill(ax, COL[0] + 148, 878, "Framework face is buried", T_ORANGE, tc=C_FR2, fsz=20)
    pill(ax, COL[0] + 372, 878, "CDRs bind", T_GREEN, tc=GREEN, fsz=20)
    ax.text(COL[0] + 4, 928, "Removing VL exposes a surface that was\nnot evolved to remain soluble on its own.",
            fontsize=fs(21), color=GREY, ha="left", va="top", family=FONT,
            linespacing=1.6)

    # ── 02: the conversion, stated as boundary conditions ──
    ax.text(COL[1] + 4, 322, "BOUNDARY CONDITIONS", fontsize=fs(19),
            fontweight="800", color=BLUE, ha="left", va="center", family=FONT)
    steps = [("1", "Lock the CDR sequences",
              "Preserve the primary binding determinants.", T_BLUE, BLUE),
             ("2", "Rebuild the former-VL face",
              "Hallmark + vernier positions are context-aware.", T_ORANGE, C_FR2),
             ("3", "Score against natural repertoires",
              "~12M camelid sequences constrain plausible choices.", T_GREEN, GREEN)]
    for i, (n, head, sub, tint, accent) in enumerate(steps):
        y = 356 + i*142
        tinted_card(ax, COL[1], y, 552, 120, tint)
        step_badge(ax, COL[1] + 48, y + 60, n, accent, rr=22)
        ax.text(COL[1] + 92, y + 44, head, fontsize=fs(24), fontweight="700",
                color=NAVY, ha="left", va="center", family=FONT)
        ax.text(COL[1] + 92, y + 78, sub, fontsize=fs(20), color=GREY,
                ha="left", va="center", family=FONT)

    ax.add_patch(FancyArrowPatch((COL[1] + 40, 838), (COL[1] + 512, 838),
                                 arrowstyle="-|>,head_width=0.62,head_length=0.58",
                                 mutation_scale=28, linewidth=11, color=BLUE,
                                 shrinkA=0, shrinkB=0, zorder=5))
    ax.text(COL[1] + 268, 812, "CONSTRAINED DESIGN", fontsize=fs(20),
            fontweight="800", color=BLUE, ha="center", va="bottom", family=FONT)
    pill(ax, COL[1] + 132, 898, "CDRs preserved", T_BLUE, tc=BLUE, fsz=20)
    pill(ax, COL[1] + 400, 898, "Framework redesigned", T_ORANGE, tc=C_FR2, fsz=20)
    ax.text(COL[1] + 276, 950, "Example hallmark motif:  42F · 49E · 50R · 52G",
            fontsize=fs(21), fontweight="800", color=NAVY, ha="center",
            va="center", family=FONT)
    ax.text(COL[1] + 276, 980, "One valid class among many — not a universal substitution set.",
            fontsize=fs(19), color=GREY, ha="center", va="center", family=FONT)

    # ── 03: the autonomous VHH ──
    vhh_blob(ax, COL[2] + 158, 545, 205, 292)
    nx, ny = COL[2] + 322, 478
    rrect(ax, nx, ny, 104, 128, "#f7f3ec", r=16, ec="#d8d2c6", lw=2.2, z=3)
    for a, b in (((nx+25, ny+29), (nx+79, ny+99)), ((nx+79, ny+29), (nx+25, ny+99))):
        ax.plot([a[0], b[0]], [a[1], b[1]], color=RED, lw=6,
                solid_capstyle="round", alpha=0.75, zorder=5)
    ax.text(nx + 52, ny + 152, "no VL", fontsize=fs(20), fontweight="700",
            color=GREY, ha="center", va="center", family=FONT)

    for i, (h, s) in enumerate([("~15 kDa single domain", "Compact, genetically simple format"),
                                ("Soluble without a light chain", "Framework face adapted for exposure"),
                                ("CDR-led recognition retained", "Experimental validation still required")]):
        check(ax, COL[2] + 8, 808 + i*74, h, s)

    save(fig, out, "schematic_conversion.png")


# ── 2. antibody formats ─────────────────────────────────────────────────────

def schematic_formats(out):
    fig, ax = canvas(1120)
    title(ax, 84, 58, "Antibody formats at a glance",
          "Domain architecture determines size, assembly requirements, and engineering flexibility.")

    COL = [110, 720, 1330]
    meta = [("CONVENTIONAL", T_BLUE, BLUE, "Human IgG", "2 heavy chains + 2 light chains"),
            ("CAMELID", T_PURPLE, PURPLE, "Heavy-chain antibody", "2 heavy chains · no light chains"),
            ("SINGLE DOMAIN", T_GREEN, GREEN, "VHH / nanobody", "Recombinant autonomous binder")]
    for x, (tag, tint, accent, head, sub) in zip(COL, meta):
        pill(ax, x + 100, 262, tag, tint, tc=accent, fsz=18)
        ax.text(x, 328, head, fontsize=fs(35), fontweight="800", color=NAVY,
                ha="left", va="center", family=FONT)
        ax.text(x, 372, sub, fontsize=fs(21), color=GREY, ha="left",
                va="center", family=FONT)

    for dx in (COL[1] - 46, COL[2] - 46):
        ax.plot([dx, dx + 32], [610, 610], color=DIV, lw=4,
                solid_capstyle="round", zorder=1)

    igg(ax, COL[0] + 232, 620, s=0.98)
    igg(ax, COL[1] + 232, 620, s=0.98, light=False, body=PURPLE_L,
        const=PURPLE_L, vlabel=("VHH", ""))
    vhh_blob(ax, COL[2] + 190, 600, 205, 292)

    for x, (mass, fill) in zip(COL, [("~150 kDa", NAVY), ("~80–95 kDa", PURPLE),
                                     ("~12–15 kDa", GREEN)]):
        pill(ax, x + 214, 872, mass, fill, tc="white", fsz=24)

    # derived formats, under the IgG only
    ax.text(COL[0], 930, "Derived formats", fontsize=fs(20), fontweight="800",
            color=GREY, ha="left", va="center", family=FONT)
    for lab, dx in (("Fab", 40), ("scFv", 280)):
        bx = COL[0] + dx
        domain(ax, bx, 966, 44, 52, "VL", MINT, fsz=14, r=10, lw=2.4)
        domain(ax, bx + 48, 966, 44, 52, "VH", BLUE, fsz=14, r=10, lw=2.4)
        if lab == "Fab":
            domain(ax, bx, 1022, 44, 52, "CL", MINT_D, fsz=14, r=10, lw=2.4)
            domain(ax, bx + 48, 1022, 44, 52, "CH1", BLUE, fsz=12, r=10, lw=2.4)
            ly = 1094
        else:
            ax.plot([bx + 44, bx + 48], [992, 992], color=GOLD, lw=5,
                    solid_capstyle="round", zorder=6)
            ly = 1042
        ax.text(bx + 46, ly, lab, fontsize=fs(21), fontweight="700", color=NAVY,
                ha="center", va="center", family=FONT)

    ax.text(COL[1] + 214, 942, "VHH is the N-terminal binding domain",
            fontsize=fs(21), fontweight="700", color=PURPLE, ha="center",
            va="center", family=FONT)
    ax.text(COL[1] + 214, 978, "No CH1 and no light chain to assemble.",
            fontsize=fs(20), color=GREY, ha="center", va="center", family=FONT)

    for i, h in enumerate(("One coding sequence", "Modular fusion format",
                           "Same binding site, a tenth the mass")):
        check(ax, COL[2], 940 + i*54, h)

    save(fig, out, "schematic_formats.png")


# ── 4. the pipeline, as a loop ──────────────────────────────────────────────

def schematic_pipeline(out):
    """Two lanes plus the feedback arc that makes the whole thing iterative."""
    fig, ax = canvas(1060)
    title(ax, 84, 52, "The pipeline is a loop, not a line",
          "Evaluation does not just rank the panel — it decides which framework class the next round is generated from.")

    M, GAP, N = 84, 34, 5
    BW = (VW - 2*M - (N - 1)*GAP) / N
    BH = 132
    LANE = {"design": 268, "evaluate": 560}

    lane_tag(ax, M + 66, 214, "DESIGN", BLUE)
    lane_tag(ax, M + 76, 506, "EVALUATE", PURPLE)

    design = [
        ("Input VH domain", ["a binder from a", "conventional campaign"], NAVY),
        ("Number the domain", ["ANARCI · AntPack", "IMGT scheme"], BLUE),
        ("Generate designs", ["hallmark grafting,", "vernier + consensus"], BLUE),
        ("Score — 3 lenses", ["ESM2 naturalness · ESMFold", "pLDDT · SASA patch"], BLUE),
        ("Select panel", ["track + hallmark quotas,", "controls included"], BLUE),
    ]
    evaluate = [
        ("Co-fold with target", ["Boltz + Protenix", "two independent engines"], PURPLE),
        ("Engine consensus", ["ipTM · ipSAE", "pDockQ · LIS"], PURPLE),
        ("Binding evaluation", ["PRODIGY ΔG / Kd", "runs entirely locally"], PURPLE),
        ("Paratope split", ["CDR contacts vs the", "former-VL (FR2) face"], C_FR2),
        ("Rank vs parent", ["paratope quality first,", "affinity second"], GREEN),
    ]

    gen_x = None
    for lane, rows, tint in (("design", design, "#ffffff"),
                             ("evaluate", evaluate, "#ffffff")):
        y = LANE[lane]
        for i, (head, lines, accent) in enumerate(rows):
            x = M + i*(BW + GAP)
            flowbox(ax, x, y, BW, BH, head, lines, accent=accent, tint=tint,
                    head_units=22, line_units=17)
            if i < N - 1:
                chev(ax, x + BW + 6, x + BW + GAP - 6, y + BH/2)
            if lane == "design" and head.startswith("Generate"):
                gen_x, gen_left = x + BW/2, x

    # design lane hands down to the evaluate lane
    rx = M + (N - 1)*(BW + GAP) + BW/2
    feedback_path(ax, [(rx, LANE["design"] + BH + 6), (rx, LANE["evaluate"] - 10)],
                  "#b9c2cf", lw=4.0)

    # ── the loop: the winning framework class goes back into generation ──
    ry = LANE["evaluate"] + BH
    arc_y = ry + 112
    lane_gap_x = gen_left - GAP/2          # the clear channel between stages
    entry_y = LANE["design"] + BH/2
    feedback_path(ax, [(rx, ry + 6), (rx, arc_y), (lane_gap_x, arc_y),
                       (lane_gap_x, entry_y), (gen_left - 8, entry_y)],
                  GREEN, lw=5.0)
    ax.text((rx + lane_gap_x)/2, arc_y - 20,
            "the framework class that won re-enters generation",
            fontsize=fs(22), fontweight="800", color=GREEN, ha="center",
            va="bottom", family=FONT)

    # evidence for the loop, stated plainly
    ey = arc_y + 46
    tinted_card(ax, M, ey, VW - 2*M - 470, 132, T_GREEN)
    ax.text(M + 30, ey + 40, "Round 2 → Round 3, measured",
            fontsize=fs(23), fontweight="700", color=NAVY, ha="left",
            va="center", family=FONT)
    ax.text(M + 30, ey + 78,
            "Motif class M1 took the top three places in Round 2 (best 57% CDR-driven contact) while M4 — half that panel — never passed 38%.",
            fontsize=fs(19), color=GREY, ha="left", va="center", family=FONT)
    ax.text(M + 30, ey + 104,
            "Round 3 generated 500 fresh candidates on M1 alone. Best CDR engagement rose 57% → 67%.",
            fontsize=fs(19), color=GREY, ha="left", va="center", family=FONT)

    flowbox(ax, VW - M - 430, ey, 430, 132, "In vitro validation",
            ["expression · thermostability", "SPR / BLI — PENDING"],
            accent=GREY, tint="#ffffff", dashed=True)

    save(fig, out, "schematic_pipeline.png")


# ── 3. domain anatomy — unchanged flat linear-map style ─────────────────────

def schematic_anatomy(out):
    apply_rc()
    fig = plt.figure(figsize=(12.0, 5.15))
    ax = fig.add_axes([0.0, 0.075, 1.0, 0.745])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_axis_off()

    def dom(x, y, w, h, fill, r=0.012, lw=1.3):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle=f"round,pad=0,rounding_size={r}",
                                    facecolor=fill, edgecolor=shade(fill, 0.72),
                                    linewidth=lw, zorder=3))

    segs = [("FR1", 1, 26, C_FW), ("CDR1", 27, 38, C_CDR), ("FR2", 39, 55, C_FW),
            ("CDR2", 56, 65, C_CDR), ("FR3", 66, 104, C_FW),
            ("CDR3", 105, 117, C_CDR), ("FR4", 118, 128, C_FW)]
    total = 128.0
    X0, XW, Y, Hh = 0.030, 0.940, 0.780, 0.150

    for name, lo, hi, col in segs:
        x = X0 + XW*(lo - 1)/total
        w = XW*(hi - lo + 1)/total
        dom(x, Y, w, Hh, col)
        ax.text(x + w/2, Y + Hh/2, name, ha="center", va="center", fontsize=10.6,
                fontweight="700", color="white" if col == C_CDR else INK2, zorder=5)
        ax.text(x + w/2, Y - 0.040, f"{lo}–{hi}", ha="center", va="top",
                fontsize=9.0, color=MUTED, zorder=5)

    fx0 = X0 + XW*38/total
    fx1 = X0 + XW*55/total
    ax.add_patch(FancyBboxPatch((fx0, Y - 0.012), fx1 - fx0, Hh + 0.024,
                                boxstyle="round,pad=0,rounding_size=0.012",
                                facecolor="none", edgecolor=C_FR2,
                                linewidth=2.4, zorder=8))

    PX0, PX1, PY, PH = 0.135, 0.865, 0.170, 0.330
    ax.add_patch(FancyBboxPatch((PX0, PY), PX1 - PX0, PH,
                                boxstyle="round,pad=0,rounding_size=0.020",
                                facecolor=CARD, edgecolor="none", zorder=0))
    for xa, xb in ((fx0, PX0), (fx1, PX1)):
        ax.plot([xa, xb], [Y - 0.090, PY + PH], color=C_FR2, lw=1.3,
                alpha=0.55, ls=(0, (4, 3)), zorder=1)

    ax.text((PX0 + PX1)/2, PY + PH - 0.038,
            "FR2 expanded — the hallmark tetrad that replaces the light-chain interface",
            ha="center", va="top", fontsize=10.8, fontweight="700", color=C_FR2)

    hall = [(42, "V → F/Y", "fills the gap VL left"),
            (49, "G → E", "restores solubility"),
            (50, "L → R", "removes VL dependency"),
            (52, "W → G/L", "repacks against CDR3")]
    inner, cgap = PX1 - PX0 - 0.070, 0.020
    cw = (inner - 3*cgap)/4
    for i, (pos, sub, why) in enumerate(hall):
        cx = PX0 + 0.035 + i*(cw + cgap)
        ax.add_patch(FancyBboxPatch((cx, PY + 0.045), cw, 0.175,
                                    boxstyle="round,pad=0,rounding_size=0.018",
                                    facecolor=SURFACE, edgecolor=shade(C_FR2, 1.55),
                                    linewidth=1.5, zorder=3))
        ax.text(cx + cw/2, PY + 0.180, f"IMGT {pos}", ha="center", va="center",
                fontsize=9.4, color=MUTED, fontweight="700", zorder=5)
        ax.text(cx + cw/2, PY + 0.132, sub, ha="center", va="center",
                fontsize=14.5, color=C_FR2, fontweight="800", zorder=5)
        ax.text(cx + cw/2, PY + 0.078, why, ha="center", va="center",
                fontsize=9.6, color=INK2, zorder=5)

    add_title(fig, "Anatomy of the domain",
              "IMGT coordinates for a VHH. Specificity lives in the loops; solo stability lives in the face — and only the face is edited.",
              x=0.030)
    add_legend(fig, [("CDR loops — never modified", C_CDR),
                     ("Framework — the design space", C_FW),
                     ("FR2 / former-VL face", C_FR2)], y=0.022)
    save(fig, out, "schematic_anatomy.png")


if __name__ == "__main__":
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(here, "docs", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    print("Rendering README schematics")
    schematic_conversion(a.out)
    schematic_formats(a.out)
    schematic_anatomy(a.out)
    schematic_pipeline(a.out)
