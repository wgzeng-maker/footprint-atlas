"""Rebuild the paired-call illustrations from published result tables. No plotting library."""

import argparse
from xml.etree import ElementTree

from reporter_figures import (
    ROOT,
    Plot,
    read,
    INK,
    WHITE,
    MUTED,
    TEAL,
    BG,
    RULE,
    LIGHT,
    BLUE,
)

ORANGE = "#9E421F"
WARM = "#FCF0E9"
FADE = "#DCE7EC"
DARK = "#254A65"


def observed(name, group, **kwargs):
    return [
        r for r in read(name, group) if all(r[k] == str(v) for k, v in kwargs.items())
    ]


def heading(p, label, title, detail):
    p.section(42, 43, label)
    p.text(42, 89, title, 34, INK, True)
    p.text(42, 126, detail, 20, MUTED)


def denominator():
    (r,) = observed(
        "block8", "swaps", series="dose", level=1000, background=2, rep=1, view="gapped"
    )
    title = "The same count answers two different questions"
    p = Plot(
        title,
        "Paired calls on different DNA versions. Of the reads with both positions readable, the fraction unmarked at both rose. Of those unmarked at the left, the fraction also unmarked at the right fell.",
        698,
    )
    heading(
        p,
        "MEASURED REPORTERS     /     DOUGHTY ET AL.     •     24 HOURS     •     BACKGROUND 2, REPLICATE 1",
        title,
        "One DNA block was replaced. Count reads unmarked at both edges, positions 533 and 554.",
    )
    for j, (k, label, field) in enumerate(
        [
            ("readable", "Out of all reads with both ends readable", "observed"),
            ("left", "Out of those already unmarked on the left", "within"),
        ]
    ):
        y = 156 + j * 206
        color = (TEAL, ORANGE)[j]
        p.rect(42, y, 1036, 192, BG, 10)
        p.text(66, y + 40, label, 24, INK, True)
        for i, side in enumerate(("before", "after")):
            n = int(r[side + "_" + k])
            d = int(r[side + "_joint"])
            yy = y + 88 + 58 * i
            p.text(66, yy + 6, f"{7 + i} intact sites", 18, MUTED, True)
            p.rect(216, yy - 15, 407, 30, FADE, 3)
            p.rect(216, yy - 15, 407 * d / n, 30, color, 3)
            p.text(641, yy + 7, f"{100 * d / n:.1f}%", 21, color, True)
            p.text(733, yy + 6, f"{d:,} / {n:,}", 18, INK)
        p.line(888, y + 63, 888, y + 165)
        p.text(979, y + 111, f"{100 * float(r[field]):+.1f}", 31, color, True, "middle")
        p.text(979, y + 139, "points", 17, MUTED, False, "middle")
    p.text(
        42,
        602,
        "The group unmarked on the left grew faster than the count unmarked at both ends.",
        21,
        INK,
        True,
    )
    p.text(
        42,
        637,
        "Each bar uses the denominator beside it. Reads come from separate samples of the two reporters.",
        18,
        MUTED,
    )
    p.text(
        42,
        665,
        "An unmarked position can reflect protection or a missed label. The second change is uncertain.",
        18,
        MUTED,
    )
    return p.save()


def series():
    title = "The two DNA backgrounds diverged at later times"
    p = Plot(
        title,
        "At the eighth block, unmarked right ends became more common among unmarked left ends in one background and less common in the other at 8, 24 and 48 hours. Replicates are shown separately.",
        738,
    )
    heading(
        p,
        "MEASURED REPORTERS     /     MAIN TIME SERIES     •     BLOCK 8     •     7 TO 8 INTACT SITES",
        title,
        "Change in the unmarked fraction at 554 among reads unmarked at 533. One dot per replicate.",
    )
    z = observed("block8", "swaps", series="main", view="gapped")
    times = [
        ("0", "Untreated"),
        ("1", "Spin-down"),
        ("10", "10 min"),
        ("30", "30 min"),
        ("120", "2 h"),
        ("480", "8 h"),
        ("1440", "24 h"),
        ("2880", "48 h"),
    ]
    p.rect(42, 451, 1036, 145, BG, 8)
    for i, (t, label) in enumerate(times):
        p.text(57, 224 + 46 * i + 6, label, 18, INK, i >= 5)
    for j, c in enumerate((TEAL, BLUE)):
        first = 200 + j * 456
        p.text(first + 190, 171, f"Background {j + 1}", 20, c, True, "middle")
        for v in (-10, -5, 0, 5, 10):
            x = first + 193 + v * 18
            p.line(x, 197, x, 595, INK if v == 0 else RULE, 1.7 if v == 0 else 1)
            p.text(x, 624, f"{v:+d}" if v else 0, 17, MUTED, False, "middle")
        for i, (t, label) in enumerate(times):
            q = sorted(
                (r for r in z if (r["background"], r["level"]) == (str(j + 1), t)),
                key=lambda r: r["rep"],
            )
            if len(q) != 2:
                raise ValueError("Expected two replicates")
            for b, r in enumerate(q):
                x = first + 193 + float(r["within"]) * 1800
                p.dot(x, 224 + 46 * i + 8 * (2 * b - 1), 6, WHITE if b else c, c)
    p.text(626, 656, "Change in percentage points", 17, MUTED, True, "middle")
    p.text(
        42,
        693,
        "Filled and open dots distinguish the two replicates. Time labels denote separate collections of reads.",
        18,
        INK,
    )
    p.text(
        42,
        720,
        "A separate pilot showed a weaker pattern. These samples cannot establish an onset time.",
        18,
        MUTED,
    )
    return p.save()


def blanks():
    title = "Two missing calls can hide the pairing"
    p = Plot(
        title,
        "Four illustrative molecules. Keeping both site totals and every recorded call unchanged, two different assignments to blanks produce 100% and 50% right protection among left-protected reads.",
        735,
    )
    heading(
        p,
        "ILLUSTRATION     /     SAME READS AND SAME SITE TOTALS",
        title,
        "Each line represents a molecule. A solid dot means protected, an open dot means accessible.",
    )
    for j, (name, calls, caption, c) in enumerate(
        [
            ("Recorded calls", ("11", "00", "1?", "0?"), "Two gaps", MUTED),
            ("Possibility A", ("11", "00", "11", "00"), "2 of 2    /    100%", TEAL),
            ("Possibility B", ("11", "00", "10", "01"), "1 of 2    /    50%", BLUE),
        ]
    ):
        x = 42 + 350 * j
        p.rect(x, 159, 335, 342, BG, 9)
        p.text(x + 25, 195, name, 22, INK, True)
        p.text(x + 88, 233, "Left", 18, MUTED, False, "middle")
        p.text(x + 244, 233, "Right", 18, MUTED, False, "middle")
        for i, molecule in enumerate(calls):
            y = 267 + 49 * i
            if molecule[0] == "1":
                p.rect(x + 18, y - 20, 299, 40, "#D6EDE7", 6)
            p.line(x + 32, y, x + 303, y, "#96ACB6", 2)
            for k, v in enumerate(molecule):
                xx = x + 88 + k * 156
                if k == 1 and i >= 2:
                    p.rect(xx - 17, y - 17, 34, 34, "#F7D4AC", 5)
                if v == "?":
                    p.text(xx, y + 8, "?", 22, ORANGE, True, "middle")
                else:
                    p.dot(xx, y, 10, INK if v == "1" else WHITE, INK)
        p.text(x + 167, 469, caption, 21, c, True, "middle")
    p.text(
        42,
        543,
        "Both possibilities give exactly two protected calls at each site.",
        23,
        INK,
        True,
    )
    p.text(
        42,
        581,
        "Now look only at the two molecules protected on the left, shaded green.",
        20,
        INK,
    )
    p.text(
        42,
        613,
        "How many are also protected on the right? The answer depends on the orange squares.",
        20,
        INK,
    )
    p.line(42, 648, 1078, 648)
    p.text(
        42,
        683,
        "We ran the same check on measured mouse reads, keeping every known call fixed.",
        18,
        MUTED,
    )
    p.text(
        42,
        710,
        "Every blank got one consistent value even when the same position was part of several pairs.",
        18,
        MUTED,
    )
    return p.save()


def score():
    rows = observed(
        "reference_scores", "recheck", draws=192, minimum=5, panel="all", units="pairs"
    )
    costs = {r["model"]: float(r["mae"]) for r in rows}
    (f,) = observed("fixed_summary", "recheck", draws=192, panel="all")
    (coverage,) = observed(
        "coverage", "recheck", draws=192, minimum=5, maximum=100, chrom="all"
    )
    title = "Pairing helped where both sites could be read"
    p = Plot(
        title,
        "Using model pairing reduced average error from 7.32 to 5.71 percentage points. Either method can win on all retained rows. Missing calls were varied with every site total held fixed.",
        718,
    )
    heading(
        p,
        "MOUSE     /     MEASURED ORIGINAL DNA     •     275 PAIRS IN 82 REGIONS",
        title,
        "Given both site counts, estimate protection on the right among molecules protected on the left.",
    )
    p.section(
        42,
        184,
        "1     READABLE MOLECULES     /     MEAN ABSOLUTE ERROR IN POINTS     •     LOWER IS BETTER",
    )
    for i, (k, label, c) in enumerate(
        [
            ("independent", "Treat sites as independent", MUTED),
            ("margins", "Distance, coverage and site totals", BLUE),
            ("paired", "Also use pairing from SMFNet", TEAL),
        ]
    ):
        y = 229 + i * 54
        v = costs[k]
        p.text(42, y + 7, label, 20, INK, i == 2)
        p.rect(483, y - 15, 50 * v, 30, c, 3)
        p.text(497 + 50 * v, y + 7, f"{v:.2f}", 21, c, True)
    p.rect(42, 382, 1036, 61, LIGHT, 8)
    p.text(
        59,
        420,
        f"The error fell by {float(coverage['observed']):.2f} points. The typical pair was readable on {float(coverage['read']):.0f}% of retained molecules.",
        20,
        INK,
        True,
    )
    p.section(
        42,
        493,
        "2     ALL RETAINED MOLECULES     /     HOW MUCH COULD PAIRING HELP OR HURT?",
    )
    for field, x, label, c in [
        ("low", 42, "more error", ORANGE),
        ("high", 567, "less error", TEAL),
    ]:
        v = abs(float(f[field]))
        p.rect(x, 516, 508, 68, WARM if field == "low" else LIGHT, 8)
        p.text(x + 254, 559, f"{v:.2f} points {label}", 24, c, True, "middle")
    p.text(
        42,
        626,
        "Both extremes are possible with the same measured calls and the same assumed total at each site.",
        19,
        INK,
    )
    p.text(
        42,
        660,
        "Only the allocation of missing calls changed. These extremes say what the data leave open.",
        18,
        MUTED,
    )
    p.text(
        42,
        688,
        "We held out one region at a time. The edited mouse sequences have no matching measurements.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    for folder, draw in [
        ("swaps", denominator),
        ("swaps", series),
        ("recheck", blanks),
        ("recheck", score),
    ]:
        svg = draw()
        ElementTree.fromstring(svg)
        path = ROOT / folder / (draw.__name__ + ".svg")
        if opt.write:
            path.write_text(svg, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != svg:
            raise ValueError("Figure differs")
        print(path.name)
