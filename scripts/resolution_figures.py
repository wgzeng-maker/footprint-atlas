"""Source-driven figures for the measured, three-position conditional comparisons."""

import argparse
import sys
from xml.etree import ElementTree

from reporter_figures import (
    Plot,
    ROOT,
    INK,
    TEAL,
    BLUE,
    MUTED,
    WHITE,
    BG,
    RULE,
    LIGHT,
)

sys.path.insert(0, str(ROOT))
from resolution.terminal import comparison, results, one  # noqa: E402


def measured():
    r = comparison("8-20", "balanced")
    if r != comparison("8-20", "peak") or tuple(r["probabilities"]) != (10, 11, 12):
        raise ValueError("Illustrative choice changed")
    p = Plot(
        "Do the two DNA versions differ beyond their pairs?",
        "In region 8-20, 24 of 52 reference and 12 of 50 alternate reads carry three protected calls. At fixed pairs and pooled counts, 12 is the most probable alternate count under equal three-way odds.",
        595,
    )
    p.section(40, 42, "HUMAN FIBER-SEQ    /    REGION 8-20    /    MEASURED MOLECULES")
    p.text(40, 89, "A large difference can come from simpler patterns", 32, INK, True)
    p.text(
        40,
        126,
        "The two score-based rules picked the same three positions. We checked them on separate reads.",
        20,
        MUTED,
    )
    p.line(40, 149, 1080, 149)
    p.text(40, 189, "Protected at all three sites?", 22, INK, True)
    p.text(40, 221, "One dot per read with all three calls.", 18, MUTED)
    p.line(536, 174, 536, 470)
    for i, (n, m) in enumerate(zip(r["num"], r["den"], strict=True)):
        y = 260 + i * 122
        color = (BLUE, TEAL)[i]
        p.text(40, y + 20, ("Reference", "Alternative")[i], 20, color, True)
        p.text(40, y + 57, f"{n} / {m}", 26, INK, True)
        p.text(181, y + 57, f"{n / m:.0%}", 20, MUTED, True)
        for j in range(m):
            p.dot(
                268 + 19 * (j % 13),
                y + 4 + 19 * (j // 13),
                7,
                color if j < n else WHITE,
                "none" if j < n else "#AABFC7",
            )
    p.text(568, 189, "What if the pairs already explain it?", 22, INK, True)
    p.text(568, 221, "Fix the pair counts and pooled patterns.", 18, MUTED)
    p.text(568, 263, "Alternative count", 16, MUTED, True)
    p.text(1074, 263, "Probability", 16, MUTED, True, "end")
    for i, (k, v) in enumerate(r["probabilities"].items()):
        y = 300 + i * 57
        actual = k == r["num"][1]
        color = TEAL if actual else MUTED
        if actual:
            p.rect(557, y - 31, 526, 46, LIGHT, 8)
            p.text(616, y, "observed", 16, TEAL, True)
        p.text(569, y, str(k), 23, color, True)
        p.line(729, y - 8, 963, y - 8, RULE, 7)
        p.line(729, y - 8, 729 + 234 * v, y - 8, color, 7)
        p.text(1074, y, "< 0.01%" if v < 0.0001 else f"{v:.2%}", 20, color, True, "end")
    p.text(568, 463, "Only these three counts fit the summaries.", 18, MUTED)
    p.rect(40, 499, 1040, 72, INK, 10)
    p.text(
        62,
        529,
        f"Expected {r['expected']:.2f}    /    Observed {r['num'][1]}",
        20,
        WHITE,
        True,
    )
    p.text(
        62,
        554,
        "The data give no evidence of an extra three-site change in the initial direction.",
        18,
        WHITE,
    )
    return p.save()


def selection():
    states = results()
    n = int(states["peak"]["n"])
    q = one("human_paired", band="spaced", metric="variable")
    p = Plot(
        "Which three-site comparisons could work?",
        "The score-first and balanced rules leave 96 and 132 regions with more than one possible count. Only one and three have any chance at the study cutoff. Neither rule produced a passing result.",
        609,
    )
    p.section(
        40,
        42,
        "MEASURED HUMAN MOLECULES    /    236 REGIONS    /    ONE CHOICE PER RULE AND REGION",
    )
    p.text(40, 89, "Balanced groups left more room to test a change", 32, INK, True)
    p.text(
        40,
        125,
        "Each rule used the first reads to choose three positions. The rest of the reads checked that choice.",
        20,
        MUTED,
    )
    for i, (x, t) in enumerate(
        ((40, "Largest early score"), (330, "Prefer well-filled groups"))
    ):
        p.dot(x + 8, 170, 8, (BLUE, TEAL)[i])
        p.text(x + 26, 177, t, 19, INK, True)
    p.text(1076, 177, "Regions out of 236", 17, MUTED, True, "end")
    p.line(40, 201, 1080, 201)
    for i, (field, label) in enumerate(
        [
            ("variable", "More than one count fits"),
            ("nominal", "Could pass a single test"),
            ("attainable", "Could pass the study cutoff"),
            ("passes", "Actually passed"),
        ]
    ):
        y = 248 + i * 73
        p.text(40, y + 6, label, 20, INK, True)
        for j, (key, color) in enumerate((("peak", BLUE), ("balanced", TEAL))):
            v = int(states[key][field])
            a = y - 13 + j * 26
            p.rect(410, a - 7, 592, 14, BG, 5)
            if v:
                p.rect(410, a - 7, v * 592 / n, 14, color, 0 if v < 4 else 4)
            p.text(1076, a + 7, str(v), 21, color, True, "end")
    p.rect(40, 518, 1040, 70, LIGHT, 10)
    p.text(
        60,
        547,
        f"In {q['balanced_only']} regions, only balancing left a choice. In {q['peak_only']}, only the largest score did.",
        19,
        TEAL,
        True,
    )
    p.text(
        60,
        573,
        "A single test uses 0.05. The study required 0.05 / 708 for a selected direction across three rules.",
        17,
        INK,
    )
    return p.save()


def mouse():
    rows = [
        one("mouse", order=str(i), grid="gch", library="pooled", band="all")
        for i in (1, 2, 3)
    ]
    p = Plot(
        "How much information remains as we add a position?",
        "Among 52,483 GCH triples with recorded comparisons, 12,440 had enough molecules for any move and 14 had any move with the observed margins.",
        481,
    )
    p.section(40, 42, "TWO MOUSE STRAINS    /    66 REGIONS    /    MEASURED FRAGMENTS")
    p.text(40, 87, "Coverage alone can overstate what the reads tell us", 31, INK, True)
    p.text(
        40,
        125,
        "Each column counts sets of positions. Each row adds a condition for comparing the strains.",
        20,
        MUTED,
    )
    p.rect(40, 154, 1040, 48, INK, 5)
    p.text(58, 185, "Requirement", 17, WHITE, True)
    for j, label in enumerate(("One site", "Two sites", "Three sites")):
        p.text(710 + j * 173, 185, label, 18, WHITE, True, "end")
    for j, (key, label) in enumerate(
        [
            ("called", "Complete reads on both versions"),
            ("depth", "Enough reads to allow a different arrangement"),
            ("variable", "Another count fits the measured summaries"),
            ("allowed05", "A count could pass one directional test"),
        ]
    ):
        y = 236 + j * 49
        p.rect(
            40,
            y - 32,
            1040,
            47,
            LIGHT if key == "variable" else (BG if j % 2 else WHITE),
        )
        t = TEAL if key == "variable" else INK
        p.text(58, y, label, 19, t, key == "variable")
        for k, row in enumerate(rows):
            p.text(710 + k * 173, y, f"{int(row[key]):,}", 21, t, True, "end")
    p.text(
        40,
        433,
        "We hold lower-order counts and the pooled patterns fixed. A single test uses 0.05.",
        18,
        MUTED,
    )
    p.text(
        40,
        459,
        "Choices overlap. No individual difference passed the correction for searching the full grid.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for draw in (measured, selection, mouse):
        path = ROOT / "resolution" / (draw.__name__ + ".svg")
        content = draw()
        ElementTree.fromstring(content)
        if args.write:
            path.write_text(content, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != content:
            raise ValueError(f"Stale {path.name}")
    print("Verified three measured-resolution figures.")
