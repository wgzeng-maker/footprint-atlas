"""Draw the reporter study and export the complete undirected pair graph."""

import argparse
import csv
import gzip
from html import escape
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]
INK = "#152D42"
MUTED = "#455D6E"
TEAL = "#00766C"
LIGHT = "#E6F4F0"
BLUE = "#2858A3"
RED = "#BB472E"
RULE = "#D7E1E6"
BG = "#F4F7F8"
WHITE = "#FFFFFF"


def read(name, folder="expression"):
    with (ROOT / folder / "results" / f"{name}.csv").open(
        encoding="ascii", newline=""
    ) as src:
        return list(csv.DictReader(src))


class Plot:
    def __init__(self, title, desc, height):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="{height}" viewBox="0 0 1120 {height}" role="img">',
            f"<title>{escape(title)}</title><desc>{escape(desc)}</desc>",
            '<g font-family="DejaVu Sans, Arial, sans-serif">',
        ]
        self.rect(0, 0, 1120, height, WHITE)

    def text(self, x, y, s, size=18, color=INK, bold=False, align="start"):
        weight = 700 if bold else 400
        self.parts.append(
            f'<text x="{x:.1f}" y="{y:.1f}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{align}">{escape(str(s))}</text>'
        )

    def rect(self, x, y, w, h, color, corner=0):
        self.parts.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{color}" rx="{corner}"/>'
        )

    def dot(self, x, y, r, c, stroke="none"):
        self.parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{c}" stroke="{stroke}" stroke-width="1.6"/>'
        )

    def line(self, x, y, x2, y2, c=RULE, w=1.5):
        self.parts.append(
            f'<line x1="{x:.1f}" y1="{y:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}"/>'
        )

    def section(self, x, y, text):
        self.text(x, y, text, 16, TEAL, True)

    def save(self):
        return "\n".join(self.parts + ["</g>", "</svg>", ""])


def forecast():
    rows = read("scores", "activation")
    score = {(r["panel"], r["model"]): float(r["mae_pp"]) for r in rows}
    p = Plot(
        "Does it help to know which sites are occupied together?",
        "Two toy populations have two TFs per molecule on average. Adding pair covariance increased error on both measured reporter panels.",
        705,
    )
    p.section(46, 44, "01   /   EARLY BINDING AND LATER PROMOTER STATE")
    p.text(46, 93, "Same average binding, different molecules", 36, INK, True)
    p.text(
        46,
        128,
        "Illustration with four sites and four DNA molecules per group. Filled circles are occupied sites.",
        19,
        MUTED,
    )
    for x, title, example in [
        (46, "Two TFs on every molecule", ("1100", "0110", "0011", "1001")),
        (570, "Four TFs or none", ("1111", "1111", "0000", "0000")),
    ]:
        p.rect(x, 152, 502, 205, BG, 10)
        p.text(x + 25, 188, title, 21, INK, True)
        for i, molecule in enumerate(example):
            y = 222 + 33 * i
            p.line(x + 30, y, x + 470, y, "#9DADB9", 2)
            for j, v in enumerate(molecule):
                p.dot(x + 95 + j * 104, y, 9, TEAL if v == "1" else WHITE, TEAL)
    p.text(
        46,
        392,
        "At each site, half the molecules show binding in both groups.",
        20,
        INK,
        True,
    )
    p.line(46, 416, 1074, 416)
    p.section(46, 449, "MEASURED REPORTERS    /    FORECAST FROM 2 TO 8 HOURS")
    p.text(
        46, 486, "Mean absolute error in percentage points. Lower is better.", 19, MUTED
    )
    for x, (panel, title) in zip(
        (442, 771), (("main", "Main study"), ("control", "Other samples")), strict=True
    ):
        p.text(x, 523, title, 18, INK, True)
        for i, (k, label, c) in enumerate(
            (
                ("baseline", "Site summaries", BLUE),
                ("cluster", "Add TF clustering", RED),
                ("constant", "Mean binding equation", TEAL),
            )
        ):
            y = 551 + i * 41
            if panel == "main":
                p.text(46, y + 6, label, 19)
            val = score[panel, k]
            p.rect(x, y - 9, val * 41, 18, c, 3)
            p.text(x + val * 41 + 11, y + 6, f"{val:.2f}", 18, c, True)
    p.text(
        46,
        680,
        "Doughty et al. (2024)   /   21 reporter designs measured twice per panel   /   Activity inferred from footprints",
        16,
        MUTED,
    )
    return p.save()


def profile():
    with gzip.open(ROOT / "expression/positions.csv.gz", "rt", encoding="ascii") as f:
        records = [
            r
            for r in csv.DictReader(f)
            if r["mode"] == "dedup"
            and r["assay"] == "reporter"
            and 274 <= int(r["position"]) <= 535
        ]
    result = []
    for pos in sorted({int(x["position"]) for x in records}):
        site = [r for r in records if int(r["position"]) == pos]
        values = {
            (r["dose"], r["rep"], r["sort"]): 1 - int(r["protected"]) / int(r["called"])
            for r in site
        }
        delta = [
            100 * (val - values[d, r, "OFF"])
            for (d, r, g), val in values.items()
            if g == "ON"
        ]
        assert len(delta) == 8
        result.append(
            (pos, site[0]["region"] == "motif", mean(delta), min(delta), max(delta))
        )
    return result


def marks():
    p = Plot(
        "The DNA between motifs helps distinguish expression groups",
        "In all eight matched comparisons, On samples have more marks at each of 13 sites between seven motifs. Ranking goes from 55.6 percent at the motif positions to 61.6 percent with one additional count.",
        820,
    )
    p.section(46, 43, "02   /   A DIFFERENT QUESTION   ·   EXPRESSION AT THE SAME DOSE")
    p.text(46, 91, "What happens between the binding sites?", 35, INK, True)
    p.text(
        46,
        126,
        "The 13 positions between motifs carry more accessibility marks in the On group at every dose and replicate.",
        18,
        MUTED,
    )
    p.dot(54, 166, 6, BLUE)
    p.text(69, 172, "14 motif edges", 17)
    p.dot(268, 166, 6, TEAL)
    p.text(284, 172, "13 positions in the gaps", 17)
    p.text(1072, 172, "Mean On minus Off, percentage points", 17, MUTED, False, "end")

    def x(k):
        return 99 + (k - 274) * 940 / 261

    def y(f):
        return 368 - f * 11

    for j in range(7):
        left = 274 + 40 * j
        mid = (x(left) + x(left + 21)) / 2
        p.rect(x(left) - 6, 198, x(left + 21) - x(left) + 12, 235, "#F1F5FB", 4)
        p.text(mid, 222, f"Motif {j + 1}", 15, BLUE, True, "middle")
    for v in (-5, 0, 5, 10):
        p.line(84, y(v), 1055, y(v), "#98AAB9" if v == 0 else RULE, 2 if v == 0 else 1)
        p.text(68, y(v) + 6, "0" if v == 0 else f"{v:+}", 16, MUTED, False, "end")
    for pos, inside, d, _, _ in profile():
        color = BLUE if inside else TEAL
        p.line(x(pos), y(0), x(pos), y(d), color, 3)
        p.dot(x(pos), y(d), 4.9, color, WHITE)
    p.text(86, 459, "274", 15, MUTED)
    p.text(570, 459, "Reporter position in bases", 15, MUTED, False, "middle")
    p.text(1055, 459, "535", 15, MUTED, False, "end")
    p.line(46, 479, 1074, 479)
    p.text(46, 523, "How often does the On molecule rank higher?", 25, INK, True)
    p.text(
        46,
        555,
        "One On and one Off row, both from held samples. Chance is 50%.",
        18,
        MUTED,
    )
    a = [r for r in read("gaps_dedup") if r["on"] == r["off"]]
    b = [r for r in read("all_pairs_dedup") if r["assay"] == "reporter"]
    tracks = [
        ("14 motif positions and total", a, "baseline_auc", BLUE),
        ("Add 91 pairs among those positions", a, "full_auc", BLUE),
        ("Add just the gap count instead", a, "gaps_baseline_auc", TEAL),
        ("53 positions and count effects", b, "baseline_auc", INK),
        ("Add all 1,378 pairs", b, "paired_auc", INK),
    ]
    p.line(496, 572, 496, 751, MUTED, 1)
    for j, (label, values, field, c) in enumerate(tracks):
        value = mean(float(r[field]) for r in values)
        yy = 593 + 35 * j
        xx = 496 + 3150 * (value - 0.5)
        p.text(46, yy + 6, label, 18, c, j == 2)
        p.rect(496, yy - 7, xx - 496, 14, c, 3)
        p.text(xx + 14, yy + 6, f"{value:.1%}", 18, c, True)
    p.text(
        46,
        791,
        "Costa et al. (2026 preprint)   /   One reporter   /   Four doses, two replicates   /   Deduplicated rows",
        16,
        MUTED,
    )
    return p.save()


def network():
    return [r for r in read("network") if r["mode"] == "dedup"]


def graph():
    edges = network()
    pos = sorted({int(r[k]) for r in edges for k in ("left", "right")})
    xml = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
        '<key id="position" for="node" attr.name="reporter_position" attr.type="int"/>',
        '<key id="repeat" for="node" attr.name="motif_number" attr.type="int"/>',
    ]
    for k in (
        "spacing",
        "mean_delta_pp",
        "mean_residual_pp",
        "positive",
        "minimum_pp",
        "maximum_pp",
    ):
        dtype = "int" if k in ("positive", "spacing") else "double"
        xml.append(f'<key id="{k}" for="edge" attr.name="{k}" attr.type="{dtype}"/>')
    xml.append('<graph id="sort_group_differences" edgedefault="undirected">')
    xml.append(
        "<desc>Difference in mismatch rates by expression group, On minus Off. Descriptive contrasts. No physical or temporal edges.</desc>"
    )
    for i, p in enumerate(pos):
        xml.append(
            f'<node id="p{p}"><data key="position">{p}</data><data key="repeat">{i // 2 + 1}</data></node>'
        )
    for n, r in enumerate(edges):
        xml.append(f'<edge id="e{n}" source="p{r["left"]}" target="p{r["right"]}">')
        xml.extend(f'<data key="{k}">{r[k]}</data>' for k in list(r)[3:])
        xml.append("</edge>")
    return "\n".join(xml + ["</graph>", "</graphml>", ""])


def heat(value):
    start = (244, 247, 249)
    end = (183, 63, 32) if value >= 0 else (32, 84, 149)
    t = min(abs(value) / 5, 1)
    return "#" + "".join(
        f"{round(a + (b - a) * t):02x}" for a, b in zip(start, end, strict=True)
    )


def pair_map():
    p = Plot(
        "Where are pairs more often mixed?",
        "Each tile shows a remaining difference in call mismatch between expression groups after preserving site frequencies, count distributions and pooled patterns.",
        735,
    )
    p.section(46, 42, "03   /   DESCRIPTIVE PAIR MAP   ·   14 POSITIONS   ·   91 PAIRS")
    p.text(46, 87, "Which pairs differ after accounting for the counts?", 33, INK, True)
    columns = network()
    pos = sorted({int(r[k]) for r in columns for k in ("left", "right")})
    data = {
        (int(x["left"]), int(x["right"])): float(x["mean_residual_pp"]) for x in columns
    }
    for i, q in enumerate(pos):
        x = 104 + i * 36
        y = 162 + i * 36
        p.text(x, 132, q, 14, INK, False, "middle")
        p.text(71, y + 5, q, 14, INK, False, "end")
        for j, k in enumerate(pos):
            c = heat(data[min(q, k), max(q, k)]) if i != j else WHITE
            p.rect(88 + j * 36, y - 16, 33, 33, c, 2)
        if i % 2 == 1:
            p.line(86, y + 18, 589, y + 18, "#BDCAD3", 1)
            p.line(x + 18, 144, x + 18, 647, "#BDCAD3", 1)
    p.section(643, 159, "READ A TILE")
    for y, s in [
        (195, "Each number marks a reporter position."),
        (223, "A mixed pair has one accessible and"),
        (251, "one protected call on the same row."),
        (301, "Each motif has two nearby positions."),
        (329, "In orange, the On group has more mixed"),
        (357, "pairs than the count model explains."),
        (385, "In blue it has fewer."),
    ]:
        p.text(643, y, s, 18)
    for i in range(11):
        p.rect(644 + i * 35, 419, 35, 24, heat(i - 5))
    for j, k in enumerate(("−5", "0", "+5")):
        p.text(661 + 175 * j, 468, k, 16, MUTED, False, "middle")
    p.text(643, 504, "On minus Off residual, percentage points", 16, MUTED)
    p.rect(633, 530, 452, 108, BG, 8)
    p.text(651, 562, "The comparison preserves each site’s", 17, INK, True)
    p.text(651, 588, "frequency and the full histogram of", 17, INK, True)
    p.text(651, 614, "how many calls are protected.", 17, INK, True)
    p.text(
        46,
        695,
        "Each pair appears twice. Average over eight comparisons. No test for a physical contact or a transition.",
        17,
        MUTED,
    )
    return p.save()


def dose_plot():
    vals = {
        (int(r["rep"]), int(r["dose"]), r["sort"]): float(r["between"])
        for r in read("standardized")
        if r["mode"] == "dedup" and r["assay"] == "reporter"
    }
    p = Plot(
        "The comparison depends on dose",
        "With the same distribution of total marks and motif-edge marks, the On group has more intervening marks at each dose. At 2 ng/mL On is lower than Off at 4 and 5 ng/mL in each replicate.",
        804,
    )
    p.section(46, 44, "04   /   SAME TOTAL MARKS   ·   SAME MARKS AT THE MOTIF EDGES")
    p.text(46, 93, "The expression comparison depends on dose", 34, INK, True)
    p.text(
        46,
        133,
        "Each dot or square shows the mean number of marks at the 13 positions between motifs.",
        19,
        MUTED,
    )
    p.dot(55, 173, 7, TEAL)
    p.text(70, 179, "On group", 18)
    p.rect(209, 166, 14, 14, BLUE, 1)
    p.text(232, 179, "Off group", 18)
    p.text(
        1075,
        179,
        "Same mix of total and motif-edge counts in all 16 samples",
        17,
        MUTED,
        False,
        "end",
    )

    def y(v):
        return 527 - (v - 7.4) * 188

    for rep, x0 in [(1, 54), (2, 593)]:
        p.text(x0 + 228, 231, f"Biological replicate {rep}", 20, INK, True, "middle")
        for tick in (7.5, 8, 8.5):
            p.text(x0 + 30, y(tick) + 5, f"{tick:.1f}", 16, MUTED, False, "end")
            p.line(x0 + 44, y(tick), x0 + 459, y(tick))
        ref = y(vals[rep, 2, "ON"])
        for x in range(x0 + 85, x0 + 440, 13):
            p.line(x, ref, x + 7, ref, TEAL, 1.6)
        for dose in range(2, 6):
            x = x0 + 85 + 112 * (dose - 2)
            off, on = (vals[rep, dose, k] for k in ("OFF", "ON"))
            p.line(x, y(off), x, y(on), "#9DAFBF", 3)
            p.rect(x - 7, y(off) - 7, 14, 14, BLUE, 1)
            p.dot(x, y(on), 8, TEAL, WHITE)
            p.text(x, y(on) - 15, f"{on:.2f}", 16, TEAL, True, "middle")
            if abs(y(off) + 22 - ref) < 15:
                p.text(x + 16, y(off) + 5, f"{off:.2f}", 16, BLUE, True)
            else:
                p.text(x, y(off) + 28, f"{off:.2f}", 16, BLUE, True, "middle")
            p.text(x, 580, dose, 18, INK, True, "middle")
    p.text(560, 612, "Doxycycline dose (ng/mL)", 18, MUTED, False, "middle")
    p.rect(43, 638, 1034, 107, LIGHT, 9)
    p.text(
        65,
        670,
        "Read down one column. At each dose the On group has more marks between motifs.",
        19,
        INK,
        True,
    )
    p.text(
        65,
        702,
        "Now follow the dashed line from On at dose 2. It sits below Off at both 4 and 5.",
        18,
        INK,
    )
    p.text(
        65,
        729,
        "Samples at different doses also differ in which cells enter the On and Off groups.",
        18,
        INK,
    )
    p.text(
        45,
        782,
        "Costa et al. (preprint)   /   Deduplicated rows   /   Shared distribution covers 59% of each sample by weight",
        16,
        MUTED,
    )
    return p.save()


def transfer_plot():
    scores = {
        (x["area"], x["contrast"]): float(x["paired_auc"])
        for x in read("transfer_summary")
        if x["mode"] == "dedup"
    }
    p = Plot(
        "The same footprint model gives very different rankings when the dose changes",
        "On ranks higher 52.3 percent of the time if it gets less drug and 75.4 percent when it gets more. All scores use held groups.",
        604,
    )
    p.section(46, 44, "05   /   CHECKING THE EFFECT OF DRUG DOSE")
    p.text(46, 92, "Which group got more drug?", 36, INK, True)
    p.text(
        46,
        130,
        "Each box shows how often an On read ranks above an Off read. Chance is 50%.",
        20,
        MUTED,
    )
    for x, area, label in (
        (46, "whole", "All 53 positions"),
        (573, "promoter", "First 11 positions only"),
    ):
        p.rect(x, 160, 502, 306, BG, 10)
        p.text(x + 24, 200, label, 23, INK, True)
        for i, level in enumerate(("low", "high")):
            p.text(x + 218 + i * 172, 244, "Off " + level, 18, MUTED, True, "middle")
            p.text(x + 24, 310 + i * 87, "On " + level, 18, MUTED, True)
        for j, k in enumerate(("both_low", "low_on", "low_off", "both_high")):
            cx = x + 138 + (j % 2) * 172
            cy = 263 + (j // 2) * 87
            color = WHITE if j in (0, 3) else ("#FBE7DF" if j == 1 else LIGHT)
            ink = INK if j in (0, 3) else (RED if j == 1 else TEAL)
            p.rect(cx, cy, 160, 76, color, 8)
            p.text(cx + 80, cy + 49, f"{scores[area, k]:.1%}", 29, ink, True, "middle")
    p.text(
        46,
        506,
        "Low is 2 ng/mL. High is 4 or 5 ng/mL. Each model uses positions, counts and all pairs.",
        19,
        INK,
    )
    p.text(
        46,
        539,
        "Training stays fixed within each comparison. The shaded cells swap which group got more drug.",
        18,
        MUTED,
    )
    p.text(
        46,
        577,
        "Costa et al. (preprint)   /   Deduplicated reads   /   Four overlapping comparisons per box",
        16,
        MUTED,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for file, result in (
        ("activation/forecast.svg", forecast()),
        ("expression/marks.svg", marks()),
        ("expression/pairs.svg", pair_map()),
        ("expression/dose.svg", dose_plot()),
        ("expression/transfer.svg", transfer_plot()),
        ("expression/pairs.graphml", graph()),
    ):
        path = ROOT / file
        if args.write:
            path.write_text(result, encoding="utf-8")
        if path.read_text(encoding="utf-8") != result:
            raise ValueError(f"Rebuild {file}")
    print("Verified five figures and the complete undirected graph.")


if __name__ == "__main__":
    main()
