"""Regenerate the README charts from the published CSVs using only Python's standard library."""
import csv
from html import escape
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"
INK, BLUE, TEAL, RUST = "#132f47", "#235587", "#007d70", "#b64b21"
GRAY, GRID = "#486278", "#d4e0e7"


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class Chart:
    def __init__(self, height, title, description):
        self.elements = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="{height}" '
            f'viewBox="0 0 1000 {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
            f'<rect width="1000" height="{height}" fill="#f7fafb"/>',
            '<g font-family="Arial, Helvetica, sans-serif">',
        ]
        self.text(34, 47, title, INK, 29, bold=True)

    def text(self, x, y, label, color=GRAY, size=18, anchor="start", bold=False):
        weight = 700 if bold else 400
        self.elements.append(
            f'<text x="{x:.1f}" y="{y:.1f}" fill="{color}" font-size="{size}" '
            f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(label))}</text>'
        )

    def line(self, x1, y1, x2, y2, color=GRID, width=1, dashed=False):
        dash = ' stroke-dasharray="6 5"' if dashed else ""
        self.elements.append(
            f'<path d="M{x1:.1f} {y1:.1f} L{x2:.1f} {y2:.1f}" stroke="{color}" '
            f'stroke-width="{width}"{dash}/>'
        )

    def marker(self, x, y, color, square=False, radius=8):
        if square:
            geometry = (f'rect x="{x-radius:.1f}" y="{y-radius:.1f}" '
                        f'width="{radius*2}" height="{radius*2}" rx="2"')
        else:
            geometry = f'circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}"'
        self.elements.append(f'<{geometry} fill="{color}" stroke="white" stroke-width="2"/>')

    def save(self, name):
        (OUT / name).write_text("\n".join(self.elements + ["</g>", "</svg>", ""]), encoding="utf-8")


def campaign():
    second = rows("results/round2_binding_screen.csv")
    third = rows("results/round3_master_summary.csv")
    points = {r["design"]: (float(r["cdr_frac"]), float(r["dG"])) for r in second}
    points.update({r["design"]: (float(r["cdr_contact_frac__PRODIGY+AntPack"]),
                                 float(r["binding_dG_kcalmol__PRODIGY"])) for r in third})
    share, energy = points["PARENT"]
    assert len(points) == 19 and not any(s > share and e < energy for s, e in points.values())
    chart = Chart(592, "No design surpassed the parent on both measures",
                  "Predicted binding energy versus the share of contacts from heavy-chain CDRs. "
                  "The shaded area above and to the right of the parent is empty.")
    for x, label, color, square in [(42, "Round 2", BLUE, True), (176, "Round 3", TEAL, False),
                                    (307, "Parent VH", RUST, False)]:
        chart.marker(x, 82, color, square)
        chart.text(x+16, 88, label, INK)
    chart.text(960, 88, "Each point is a modeled complex", anchor="end")
    chart.text(34, 135, "Predicted ΔG (kcal/mol)   ↑  More favorable", INK, 19, bold=True)

    def x(frac):
        return 94 + (frac * 100 - 28) * 19.5

    def y(dg):
        return 502 + (dg + 9.5) * 86

    px, py = x(share), y(energy)
    chart.elements.append(f'<rect x="{px:.1f}" y="158" width="{952-px:.1f}" '
                          f'height="{py-158:.1f}" fill="#ddf1eb"/>')
    for pct in range(30, 71, 5):
        xx = x(pct/100)
        chart.line(xx, 158, xx, 502)
        chart.text(xx, 531, f"{pct}%", anchor="middle")
    for energy_tick in range(-13, -9):
        yy = y(energy_tick)
        chart.line(94, yy, 952, yy)
        chart.text(78, yy+6, f"−{abs(energy_tick)}", anchor="end")
    chart.line(px, 158, px, 502, RUST, 1.6, True)
    chart.line(94, py, 952, py, RUST, 1.6, True)
    chart.text(853, 219, "Better on both", TEAL, 20, "middle", True)
    chart.text(853, 249, "0 designs", TEAL, 19, "middle")
    for name, (frac, dg) in points.items():
        early = name.startswith("R2")
        color = RUST if name == "PARENT" else BLUE if early else TEAL
        chart.marker(x(frac), y(dg), color, early, 10 if name == "PARENT" else 8)
    for name, dx, dy, color in [("R2-04", 16, 6, BLUE), ("R3-09", 15, 6, TEAL),
                                ("PARENT", -15, -17, RUST), ("R3-01", 14, -5, TEAL)]:
        frac, dg = points[name]
        chart.text(x(frac)+dx, y(dg)+dy, "Parent" if name == "PARENT" else name,
                   color, 18, "end" if dx < 0 else "start", True)
    chart.text(524, 570, "Share of interface contacts from heavy-chain CDRs  →", INK, 20, "middle", True)
    chart.save("campaign-tradeoff.svg")


def length():
    data = {r["model"]: r for r in rows("analysis/cdr3_prediction/results/model_comparison.csv")}
    features = [
        ("median", "Training median"),
        ("sparse1__boost", "One position (IMGT 52)"),
        ("tetrad__boost", "Four hallmark positions"),
        ("tetrad_vernier__boost", "Hallmarks + vernier sites"),
        ("framework__boost", "All framework regions"),
        ("all_features__boost", "Frameworks + CDR1 and CDR2"),
    ]
    chart = Chart(491, "How closely can we estimate CDR3 length?",
                  "Average absolute error falls from 3.85 to 3.02 residues. Intervals show "
                  "95% bootstrap uncertainty across research programs.")
    chart.text(34, 82, "Mean absolute error in residues  ·  Lower is better  ·  13 held-out research programs")

    def scale(v):
        return 365 + (float(v) - 2.7) * 350

    for tick in [2.8, 3, 3.2, 3.4, 3.6, 3.8, 4]:
        xx = scale(tick)
        chart.line(xx, 114, xx, 395)
        chart.text(xx, 420, f"{tick:.1f}", anchor="middle")
    for idx, (key, label) in enumerate(features):
        row = data[key]
        yy = 136 + idx * 47
        color = [GRAY, BLUE, BLUE, BLUE, BLUE, TEAL][idx]
        chart.text(34, yy+6, label, INK, 19, bold=idx == 5)
        left, middle, right = [scale(row[k]) for k in ("mae_lower", "mae", "mae_upper")]
        chart.line(left, yy, right, yy, color, 3)
        for xx in (left, right):
            chart.line(xx, yy-6, xx, yy+6, color, 2)
        chart.marker(middle, yy, color, radius=9)
        chart.text(951, yy+7, f"{float(row['mae']):.2f}", color, 21, "end", True)
    chart.text(34, 463, "The last model includes loop properties. Lines show 95% bootstrap intervals across programs.", size=17)
    chart.save("length-evidence.svg")


def overlap():
    data = rows("analysis/independent_structure_validation/results/calibration_audited.csv")
    chart = Chart(425, "CDR3 error by overlap with model training data",
                  "Median framework-aligned CDR3 alpha-carbon RMSD by overlap with the two "
                  "reference pools. Nine cases have no close match in either pool.")
    chart.text(34, 82, "Median CDR3 Cα RMSD in ångströms  ·  Lower is better")
    for xx, label, color, square in [(43, "NanoBodyBuilder2", BLUE, False), (269, "IgFold", TEAL, True)]:
        chart.marker(xx, 122, color, square)
        chart.text(xx+15, 128, label, INK)

    def x(v):
        return 375 + v * 72

    for i in range(9):
        chart.line(x(i), 152, x(i), 363)
        chart.text(x(i), 391, i, anchor="middle")
    for i, (tier, label) in enumerate([("direct/exact", "Direct or exact overlap"),
                                        ("close homologue", "Close relative"),
                                        ("no close hit detected", "No close match found")]):
        group = [r for r in data if r["combined_tier"] == tier]
        yy = 184 + i * 72
        chart.text(34, yy+6, label, INK, 19, bold=i == 2)
        chart.text(334, yy+6, f"n = {len(group)//2}", anchor="end")
        a, b = [median(float(r["cdr3_rmsd"]) for r in group if r["model"] == model)
                for model in ("NanoBodyBuilder2", "IgFold")]
        chart.line(x(a), yy, x(b), yy, "#9eb1c0", 3)
        for value, offset, color, square in [(a, -15, BLUE, False), (b, 15, TEAL, True)]:
            chart.marker(x(value), yy, color, square, 9)
            chart.text(x(value)+offset, yy+7, f"{value:.2f}", color, 19,
                       "end" if offset < 0 else "start", True)
    chart.save("structure-overlap.svg")


if __name__ == "__main__":
    campaign()
    length()
    overlap()
