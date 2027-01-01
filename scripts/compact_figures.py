"""Draw the signed map and the single-molecule example from aggregate counts."""

import argparse
from collections import Counter
import csv
import gzip
from fractions import Fraction
from xml.etree import ElementTree as ET

from reporter_figures import (
    Plot,
    ROOT,
    read,
    INK,
    MUTED,
    TEAL,
    RED,
    BG,
    WHITE,
    LIGHT,
)

NAVY = "#284B70"


def compressed(name, folder="compact"):
    with gzip.open(
        ROOT / folder / "results" / (name + ".csv.gz"),
        "rt",
        encoding="ascii",
        newline="",
    ) as f:
        return list(csv.DictReader(f))


def example():
    key = "R01-G922C"
    obs = next(
        r
        for r in read("side_originals", "compact")
        if r["edit"] == key and r["method"] == "pairs"
    )
    results = {
        r["version"]: r
        for r in compressed("side_counts")
        if r["edit"] == key and r["method"] == "pairs" and r["stage"] == "Pooled"
    }
    a, b = results["original"], results["edited"]
    pos = [obs[k] for k in ("left", "middle", "right")]
    rows = [(int(obs["match_left"]), int(obs["match_right"]))] + [
        (int(r["left"]), int(r["right"])) for r in (a, b)
    ]
    if pos != ["889", "916", "1230"] or rows != [(16, 55), (86, 458), (285, 54)]:
        raise ValueError("Walkthrough counts")
    p = Plot(
        "Which side matches position 916?",
        "Among molecules where positions 889 and 1230 disagree, position 916 matches 889 on 16 of 71 measured originals, 86 of 544 predicted originals and 285 of 339 predicted edits. No edit was measured.",
        680,
    )
    p.section(42, 38, "MOUSE DNA     /     REGION R01     /     G TO C AT BASE 922")
    p.text(42, 88, "Which side matches position 916?", 37, INK, True)
    p.text(
        42,
        126,
        "Keep molecules where the outer positions disagree. The middle call must match one side.",
        20,
        MUTED,
    )
    for col, (title, palette, bits) in enumerate(
        [("Matches the left", TEAL, [0, 0, 1]), ("Matches the right", NAVY, [0, 1, 1])]
    ):
        x = 42 + col * 526
        p.rect(x, 153, 510, 135, LIGHT if col == 0 else "#ECF1F7", 10)
        p.text(x + 20, 207, title, 19, palette, True)
        p.text(x + 20, 239, "Two possible patterns", 15, MUTED)
        for j, name in enumerate(pos):
            p.text(x + 288 + 76 * j, 185, name, 16, INK, j == 1, "middle")
        for level in (0, 1):
            y = 218 + level * 39
            p.line(x + 266, y, x + 464, y, MUTED, 2.5)
            for j, bit in enumerate(bits):
                p.dot(x + 288 + 76 * j, y, 11, INK if bit ^ level else WHITE, INK)
    p.dot(54, 317, 8, INK, INK)
    p.text(75, 323, "Protected", 17, MUTED)
    p.dot(214, 317, 8, WHITE, INK)
    p.text(235, 323, "Accessible", 17, MUTED)
    p.text(1074, 323, "Schematic spacing", 16, MUTED, False, "end")
    p.line(42, 347, 1078, 347)
    start, width = 284, 552
    p.text(start, 385, "Matches left", 17, TEAL, True)
    p.text(start + width, 385, "Matches right", 17, NAVY, True, "end")
    p.text(1074, 385, "Left share", 17, INK, True, "end")
    for j, ((left, right), name) in enumerate(
        zip(
            rows,
            ["Measured original", "Predicted original", "Predicted edit"],
            strict=True,
        )
    ):
        y = 405 + 62 * j
        share = left / (left + right)
        p.text(42, y + 26, name, 20, INK, True)
        p.rect(start, y, width * share, 36, TEAL)
        p.rect(start + width * share, y, width * (1 - share), 36, NAVY)
        p.text(start + width * share / 2, y + 25, str(left), 18, WHITE, True, "middle")
        p.text(
            start + width * (1 + share) / 2,
            y + 25,
            str(right),
            18,
            WHITE,
            True,
            "middle",
        )
        p.text(950, y + 26, f"{left}/{left + right}", 18, MUTED, False, "end")
        p.text(1074, y + 26, f"{share:.1%}", 22, INK, True, "end")
    p.rect(42, 592, 1036, 68, BG, 9)
    lo, hi = [float(Fraction(obs[k])) for k in ("minimum", "maximum")]
    p.text(
        60,
        620,
        f"With any fill for the missing calls, the measured left share stays between {lo:.1%} and {hi:.1%}.",
        18,
        INK,
        True,
    )
    p.text(
        60,
        645,
        "The left preference after the edit is a model prediction. We have no measurement of this edit.",
        17,
        MUTED,
    )
    return p.save()


def matrix():
    rows = [
        r
        for r in compressed("selected")
        if r["window"] == "R04" and r["signed"] == "1" and r["cutoff"] == "10"
    ]
    coverage = {
        (int(r["left"]), int(r["right"])): (int(r["both"]), int(r["required"]))
        for r in rows
    }
    cells = {
        (r["edit"], (int(r["left"]), int(r["right"]))): int(r["sign"]) for r in rows
    }
    totals = Counter(
        r["edit"] for r in compressed("pairs", "triage") if r["edit"].startswith("R04-")
    )
    edits = sorted(totals, key=lambda a: (int(a[5:-1]), a))
    cols = sorted(coverage)
    if (len(edits), len(cols), len(cells), sum(totals.values())) != (23, 6, 75, 1195):
        raise ValueError("R04 matrix")
    p = Plot(
        "Six pairs summarize 23 edits in R04",
        "Every direction of every flagged edit is visible at least once. Only 75 of 1,195 passing links are needed for this display.",
        1110,
    )
    p.section(42, 38, "MOUSE DNA     /     R04     /     SCREEN OF 37 PREDICTED EDITS")
    p.text(42, 89, "Six pairs summarize 23 flagged edits", 36, INK, True)
    p.text(
        42,
        128,
        "The two positions agree if both look accessible or both look protected on one molecule.",
        19,
        MUTED,
    )
    for x, c, txt, s in [
        (42, TEAL, "More agreement", "+"),
        (315, RED, "Less agreement", "−"),
        (580, BG, "Below cutoff", "·"),
    ]:
        p.rect(x, 156, 40, 32, c, 5)
        p.text(x + 20, 179, s, 22, INK if c == BG else WHITE, True, "middle")
        p.text(x + 54, 178, txt, 18, INK)
    p.text(1074, 178, "* Required in every minimum", 16, MUTED, False, "end")
    p.line(42, 207, 1074, 207)
    p.text(42, 243, "Position pair", 17, INK, True)
    p.text(42, 269, "Both calls", 16, MUTED)
    for m, col in enumerate(cols):
        n, required = coverage[col]
        x = 259 + 121 * m
        p.text(
            x,
            243,
            f"{col[0]}/{col[1]}" + ("*" if required else ""),
            16,
            INK,
            True,
            "middle",
        )
        p.text(x, 269, f"{n}/254", 16, MUTED, False, "middle")
    p.text(1074, 243, "All flagged", 16, INK, True, "end")
    p.text(1074, 269, "pairs", 16, MUTED, False, "end")
    for h, edit in enumerate(edits):
        y = 288 + h * 31
        p.text(42, y + 21, edit, 17, INK, True)
        for m, col in enumerate(cols):
            x = 259 + 121 * m
            q = cells.get((edit, col), 0)
            if min(abs(a - int(edit[5:-1])) for a in col) <= 5:
                raise ValueError("Excluded readout")
            p.rect(x - 57, y, 114, 27, [BG, TEAL, RED][q], 4)
            p.text(
                x, y + 21, ["·", "+", "−"][q], 21, WHITE if q else MUTED, True, "middle"
            )
        p.text(1074, y + 21, totals[edit], 18, INK, False, "end")
    p.line(42, 1018, 1074, 1018)
    p.text(
        42,
        1051,
        "Each sign requires a change of at least 10 percentage points in two batches of predictions.",
        18,
        INK,
        True,
    )
    p.text(
        42,
        1081,
        "Column fractions count the original molecules with both calls. Only the original DNA was measured.",
        17,
        MUTED,
    )
    return p.save()


def comparison():
    rows = [
        r
        for r in compressed("list_extras")
        if r["edit"] == "R01-A923T" and r["method"] in ("display", "totals")
    ]
    if len(rows) != 12 or any(int(r["eligible"]) != 1 or r["n"] != "320" for r in rows):
        raise ValueError("Change in comparison")
    p = Plot(
        "What does a shortlist leave out?",
        "The map chose two pairs with repeated decreases, two with increases and two below the threshold. The site ranking chose six increases.",
        635,
    )
    p.section(
        42, 40, "R01     /     A TO T AT BASE 923     /     TWO LISTS OF SIX PAIRS"
    )
    p.text(42, 90, "What does a shortlist leave out?", 37, INK, True)
    p.text(
        42,
        126,
        "Each bar shows the change in agreement across 320 additional predictions per version.",
        20,
        MUTED,
    )
    for col, (k, title, sub) in enumerate(
        [
            ("display", "Compact map", "2 increases and 2 decreases repeated"),
            ("totals", "Ranked by site percentages", "6 increases repeated"),
        ]
    ):
        x = 42 + 526 * col
        p.rect(x, 156, 510, 358, BG, 12)
        p.text(x + 20, 196, title, 22, INK, True)
        p.text(x + 20, 228, sub, 18, MUTED)
        zero = x + 230
        p.line(zero, 274, zero, 499, "#859CAB", 1.8)
        for t in (-10, 0, 10, 20, 30):
            p.text(
                zero + 4.7 * t,
                264,
                str(t).replace("-", "−"),
                14,
                MUTED,
                False,
                "middle",
            )
        picks = [r for r in rows if r["method"] == k]
        for j, r in enumerate(picks):
            px = 100 * (int(r["half1"]) + int(r["half2"])) / 320
            y = 292 + 37 * j
            c = MUTED if r["both"] == "0" else TEAL if px > 0 else RED
            p.text(x + 20, y + 6, r["left"] + " / " + r["right"], 17, INK)
            p.rect(zero + min(0, 4.7 * px), y - 10, abs(4.7 * px), 20, c, 2)
            p.text(x + 490, y + 6, f"{px:+.1f}".replace("-", "−"), 18, c, True, "end")
    p.text(
        42,
        554,
        "The sign must reach 10 percentage points in both halves. Gray bars miss that cutoff.",
        18,
        INK,
        True,
    )
    p.text(
        42,
        590,
        "Both lists use the same simulations. Only the ranking on the right assumes independent sites.",
        18,
        MUTED,
    )
    return p.save()


def coverage():
    row = next(
        r
        for r in read("span_pairs", "compact")
        if r["window"] == "W24" and r["left"] == "1208" and r["right"] == "1402"
    )
    summary = next(
        r
        for r in read("original_pairs", "compact")
        if r["window"] == "W24"
        and r["left"] == "1208"
        and r["right"] == "1402"
        and r["depth"] == "64"
    )
    n, span, both, same = map(
        int, [row[k] for k in ("originals", "spanning", "readable", "agree")]
    )
    paired = float(Fraction(summary["paired"]))
    p = Plot(
        "Can missing calls explain this gap?",
        "At W24, the original prediction is above the agreement allowed by any completion of the same sample. This does not account for sampling error.",
        553,
    )
    p.section(
        42, 40, "ORIGINAL MOUSE DNA     /     W24     /     POSITIONS 1208 AND 1402"
    )
    p.text(42, 90, "Can missing calls explain this gap?", 36, INK, True)
    p.text(
        42,
        127,
        f"Both positions are readable on {both} of {n} molecules. They agree on {same} of those {both}.",
        20,
        MUTED,
    )
    x = 315

    def xx(z):
        return x + 735 * z

    for j in (0, 0.2, 0.4, 0.6, 0.8, 1):
        p.line(xx(j), 200, xx(j), 406)
        p.text(xx(j), 188, f"{j:.0%}", 16, MUTED, False, "middle")
    for h, (k, z) in enumerate([("All molecules", n), ("Spanning molecules", span)]):
        y = 255 + 110 * h
        p.text(42, y - 3, k, 20, INK, True)
        p.text(42, y + 23, f"{z - both} of {z} incomplete", 17, MUTED)
        lo, hi = same / z, (same + z - both) / z
        p.rect(xx(lo), y - 11, xx(hi) - xx(lo), 22, TEAL, 3)
        p.text(xx(lo) - 11, y + 6, f"{lo:.1%}", 17, TEAL, True, "end")
        p.text(xx(hi) + 10, y + 6, f"{hi:.1%}", 17, TEAL, True)
    x1 = xx(paired)
    p.line(x1, 200, x1, 405, RED, 3)
    p.text(x1 + 12, 215, f"{paired:.1%} model", 17, RED, True)
    p.rect(42, 435, 1036, 92, BG, 9)
    p.text(
        61,
        467,
        "Green shows all possible agreement rates after filling missing calls in this sample.",
        19,
        INK,
        True,
    )
    p.text(
        61,
        499,
        "The model gives 47 agreements in 64 predictions. Sampling noise can also affect the gap.",
        18,
        MUTED,
    )
    return p.save()


def reuse():
    groups = [r for r in read("side_groups", "compact") if r["method"] == "pairs"]
    levels = [("R01", TEAL), ("R04", NAVY)]
    p = Plot(
        "Four middle sites account for all 14 repeats",
        "The direct paired search kept eight edits in region R01 and six in R04. R01 reuses three middle positions and R04 reuses one. The marks describe predictions only.",
        720,
    )
    p.section(42, 38, "SAVED MOUSE PREDICTIONS     /     REPEATED THREE-SITE PATTERNS")
    p.text(42, 88, "Four middle sites account for all 14 repeats", 36, INK, True)
    p.text(
        42,
        126,
        "Each letter in a circle is a replacement. Follow its line to the middle readout the search chose.",
        19,
        MUTED,
    )
    for j, (w, color) in enumerate(levels):
        x = 42 + 526 * j
        # One line per combination of an edited base and a middle position.
        bins = {}
        for r in groups:
            if r["window"] != w:
                continue
            for tag in r["members"].split("|"):
                letter = tag.split("-")[1]
                bins.setdefault((letter[:-1], r["middle"]), []).append(letter[-1])
        middle_order = sorted(
            {k[1] for k in bins},
            # G922 contributes two different middle sites. Sort those by coordinate.
            key=lambda m: (min(int(b[1:]) for b, t in bins if t == m), int(m)),
        )
        bases = {k[0] for k in bins}
        total = sum(map(len, bins.values()))
        order = sorted(bins, key=lambda k: (middle_order.index(k[1]), int(k[0][1:])))
        if (total, len(bases), len(order)) != [(8, 4, 5), (6, 5, 5)][j]:
            raise ValueError("Unexpected overlap")
        p.rect(x, 154, 510, 406, BG, 12)
        p.text(x + 22, 193, w, 24, color, True)
        p.text(
            x + 488, 193, f"{total} edits at {len(bases)} bases", 19, INK, True, "end"
        )
        p.line(x + 22, 213, x + 488, 213)
        p.text(x + 22, 243, "Base", 16, MUTED, True)
        p.text(x + 132, 243, "Replace with", 16, MUTED, True)
        p.text(x + 424, 243, "Middle", 16, MUTED, True, "middle")
        for m in middle_order:
            rows = [k for k, (_, v) in enumerate(order) if v == m]
            nodes = [283 + 58 * t for t in rows]
            cy = sum(nodes) / len(nodes)
            for k, y in zip(rows, nodes, strict=True):
                z = order[k]
                p.text(x + 22, y + 7, z[0], 20, INK, True)
                p.line(x + 114, y, x + 281, y, color, 2)
                p.parts.append(
                    f'<path d="M {x + 280} {y} C {x + 333} {y} {x + 327} {cy} {x + 380} {cy}" fill="none" stroke="{color}" stroke-width="2.4"/>'
                )
                for i, letter in enumerate(sorted(bins[z])):
                    cx = x + 141 + 52 * i
                    p.dot(cx, y, 19, WHITE, color)
                    p.text(cx, y + 7, letter, 19, color, True, "middle")
            p.rect(x + 374, cy - 22, 100, 44, color, 10)
            p.text(x + 424, cy + 8, m, 22, WHITE, True, "middle")
    p.text(42, 600, "Why does G922 appear twice?", 23, INK, True)
    p.text(
        42,
        637,
        "Its A and T replacements led to middle position 912. The C replacement led to 916.",
        19,
        MUTED,
    )
    p.text(
        42,
        679,
        "Sharing a readout does not mean the molecules are identical. No edited sequence was measured.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    for_write = p.parse_args().write
    for func in (example, matrix, comparison, coverage, reuse):
        dest = ROOT / "compact" / (func.__name__ + ".svg")
        payload = func()
        ET.fromstring(payload)
        if for_write:
            dest.write_text(payload, encoding="utf-8")
        elif dest.read_text(encoding="utf-8") != payload:
            raise ValueError("Figure changed " + dest.name)
        print("Verified", dest.name)
