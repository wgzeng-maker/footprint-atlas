"""Explain the measured three-site task and the separate checks on edited predictions."""

import argparse
from collections import Counter
from itertools import combinations, product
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
    RED,
    BG,
    RULE,
    LIGHT,
)

sys.path.insert(0, str(ROOT))
from triples.terminal import gains, one  # noqa: E402


def example():
    sets = [
        [w for w in product((0, 1), repeat=3) if sum(w) % 2 == parity]
        for parity in (0, 1)
    ]
    for group in sets:
        for i, j in combinations(range(3), 2):
            if Counter((row[i], row[j]) for row in group) != Counter(
                product((0, 1), repeat=2)
            ):
                raise ValueError("Pair counts must agree.")
    p = Plot(
        "When do we need all three calls?",
        "In each illustration every pair shows all four patterns once. Only the second group includes a molecule protected at all three sites. The measured test asks which group is more likely.",
        546,
    )
    p.section(44, 43, "01   /   WHAT PAIR COUNTS CAN HIDE")
    p.text(44, 90, "Can you spot the difference?", 36, INK, True)
    p.text(
        44,
        127,
        "Each line is one molecule. A filled circle means a protected call. An open circle means accessible.",
        19,
        MUTED,
    )
    for x, label, group in zip(
        (44, 570),
        ("A   /   Zero or two protected sites", "B   /   One or three protected sites"),
        sets,
        strict=True,
    ):
        p.rect(x, 154, 506, 245, BG, 10)
        p.text(x + 23, 192, label, 22, INK, True)
        for i, row in enumerate(group):
            y = 231 + 43 * i
            if all(row):
                p.rect(x + 16, y - 19, 474, 38, LIGHT, 8)
            p.line(x + 31, y, x + 474, y, "#A3B6C1", 2)
            for j, v in enumerate(row):
                p.dot(x + 104 + j * 149, y, 11, TEAL if v else WHITE, TEAL)
    p.text(
        44,
        443,
        "Check any two positions. Both groups have the same four combinations.",
        22,
        INK,
        True,
    )
    p.text(
        44,
        481,
        "Now look for a molecule with all three positions protected. Only B has one.",
        21,
        TEAL,
        True,
    )
    p.text(
        44,
        517,
        "This is an illustration. On measured DNA, we ask which arrangement is more likely.",
        18,
        MUTED,
    )
    return p.save()


def measured():
    linear, trees = gains()

    def score(view, panel="W"):
        return one("summary", panel=panel, view=view, base="pairs", add="score")

    p = Plot(
        "The measured gain is small",
        "Change in squared probability error after adding a three-position prediction to a model using all pairs. Positive values favor the addition. The secondary panel has a wider range spanning zero.",
        665,
    )
    p.section(44, 42, "02   /   MEASURED ORIGINAL MOUSE DNA")
    p.text(44, 89, "A small gain after calibration", 36, INK, True)
    p.text(
        44,
        126,
        "Reduction in mean squared probability error after adding one three-site score to pair-based forecasts.",
        18,
        MUTED,
    )

    def px(v):
        return 464 + float(v) * 380000

    p.rect(32, 204, 1056, 110, BG, 9)
    p.text(44, 175, "Comparison", 16, MUTED, True)
    p.text(655, 175, "Lower error  →", 16, TEAL, True, "middle")
    p.text(1066, 175, "Relative gain", 16, MUTED, True, "end")
    for val in (-0.00025, 0, 0.00025, 0.0005, 0.00075, 0.001):
        p.line(
            px(val),
            192,
            px(val),
            511,
            MUTED if val == 0 else RULE,
            2 if val == 0 else 1,
        )
        p.text(
            px(val),
            538,
            "0" if val == 0 else f"{val:.5f}".replace("-", "−"),
            15,
            MUTED,
            False,
            "middle",
        )
    cases = [
        ("Linear fit", linear),
        ("Tree fit", trees),
        ("Equal weight per triple", score("equal")),
        ("Calls on both sides", score("outside")),
        ("Similar overall protection", score("matched")),
        ("Secondary panel", score("all", "R")),
    ]
    for i, (label, r) in enumerate(cases):
        y = 233 + 51 * i
        x, lo, hi = (px(r[k]) for k in ("gain", "low", "high"))
        col = MUTED if lo <= px(0) <= hi else TEAL if i < 2 else BLUE
        p.text(44, y + 6, label, 19, INK, i < 2)
        p.line(lo, y, hi, y, col, 3)
        p.line(lo, y - 7, lo, y + 7, col, 2)
        p.line(hi, y - 7, hi, y + 7, col, 2)
        p.dot(x, y, 7, col)
        p.text(1066, y + 7, f"{float(r['relative']):+.2%}", 20, col, True, "end")
    p.line(44, 561, 1076, 561)
    p.text(
        44,
        595,
        "Points show means. Bars show 95% intervals from resampling whole regions with fits held fixed.",
        18,
        MUTED,
    )
    p.text(
        44,
        627,
        f"The first five rows use {linear['n']} regions. The secondary panel uses {cases[-1][1]['n']} others. Controls use the linear fit.",
        18,
        MUTED,
    )
    return p.save()


def edits():
    r = one("nominations", panel="all", band="spaced")
    n = int(r["edits"])
    extra = one("sensitivity", source="reserve", subset="repeated")
    both = one("sensitivity", source="first", subset="repeated")
    p = Plot(
        "Which predictions hold up?",
        f"Of {n} selected edits, {r['repeat']} repeated the direction in both later samples. Only {r['attainable']} had enough possible evidence to pass both checks. None passed. These are simulations.",
        618,
    )
    p.section(44, 42, "03   /   SIMULATED SINGLE-LETTER EDITS")
    p.text(44, 89, "A striking first result can fade", 36, INK, True)
    p.text(
        44,
        127,
        f"For each of {n} edits, pick the strongest three-site change in the first 64 draws per version.",
        19,
        MUTED,
    )
    p.text(
        44,
        156,
        "Use two new batches of 64 to check that same choice. Each gap spans at least 50 bases.",
        19,
        MUTED,
    )
    p.rect(32, 184, 1056, 226, BG, 9)
    for i, (key, what, col) in enumerate(
        [
            ("repeat", "Same direction in both batches", BLUE),
            ("attainable", "Could possibly pass both tests", TEAL),
            ("passed", "Passed both tests", RED),
        ]
    ):
        y = 231 + 64 * i
        count = int(r[key])
        p.text(54, y + 7, what, 19, INK, True)
        p.rect(421, y - 11, 461, 22, "#DCE5EA", 4)
        if count:
            p.rect(421, y - 11, 461 * count / n, 22, col, 4)
        p.text(1065, y + 7, f"{count} / {n}", 22, col, True, "end")
    p.text(
        44,
        448,
        f"Each bar starts with all {n} edits. Only {both['attainable']} met both of the first two conditions.",
        19,
        MUTED,
    )
    p.text(
        44,
        481,
        "For many choices, even the most extreme result allowed by the pair counts would fall short.",
        18,
        MUTED,
    )
    p.line(44, 512, 1076, 512)
    p.text(
        44,
        553,
        f"Extra draws existed for {extra['n']} repeaters. Just {extra['repeat']} kept the direction twice again.",
        22,
        INK,
        True,
    )
    p.text(
        44,
        587,
        "These are model predictions. We have no matching measurements on the edited DNA.",
        19,
        RED,
        True,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for draw in (example, measured, edits):
        path = ROOT / "triples" / (draw.__name__ + ".svg")
        content = draw()
        ElementTree.fromstring(content)
        if args.write:
            path.write_text(content, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != content:
            raise ValueError(f"{path.name} differs from the archived result")
    print(
        "Verified the example, measured error changes and the three separate mutation counts."
    )


if __name__ == "__main__":
    main()
