"""Render the finite counterexample and the two measured comparisons."""

import argparse
import csv
import gzip
from xml.etree import ElementTree

from reporter_figures import (
    ROOT,
    Plot,
    INK,
    TEAL,
    BLUE,
    RED,
    RULE,
    MUTED,
    WHITE,
    BG,
    LIGHT,
    read,
)

HERE = ROOT / "patches"


def single(name, **filters):
    (r,) = [
        r for r in read(name, "patches") if all(r[k] == v for k, v in filters.items())
    ]
    return r


def marks():
    r = single("gaps", panel="additional", family="short")
    n = int(r["n"])
    title = "What disappears when we separate the marks?"
    p = Plot(
        title,
        "Two groups of four illustrative reads have identical totals at all three sites. A separate comparison of measured human molecules shows that shuffling more than halves the low-protection fraction.",
        688,
    )
    p.section(42, 44, "SINGLE MOLECULES     /     A THREE-POSITION EXAMPLE")
    p.text(42, 94, title, 36, INK, True)
    p.text(
        42,
        128,
        "A filled circle means protection. A row is one molecule. It counts as low if fewer than half are filled.",
        20,
        MUTED,
    )
    p.rect(43, 157, 1034, 247, BG, 14)
    for x, words, color in (
        (92, ("100", "010", "001", "111"), TEAL),
        (618, ("000", "011", "101", "110"), BLUE),
    ):
        for j in range(3):
            p.text(x + 75 * j, 190, chr(65 + j), 17, MUTED, True, "middle")
        for i, w in enumerate(words):
            y = 219 + 36 * i
            p.line(x - 22, y, x + 172, y, RULE, 2)
            for j, bit in enumerate(w):
                p.dot(x + 75 * j, y, 10, color if bit == "1" else WHITE, color)
            low = w.count("1") < 2
            p.text(
                x + 196,
                y + 6,
                "LOW" if low else "high",
                16,
                color if low else MUTED,
                low,
            )
        p.text(
            x + 302,
            275,
            f"{sum(w.count('1') < 2 for w in words)} of 4",
            31,
            color,
            True,
        )
        p.text(x + 302, 308, "count as low", 18, MUTED)
    p.line(560, 182, 560, 352)
    p.text(
        560,
        383,
        "Each column still has two filled circles. The marks occur together differently.",
        18,
        INK,
        True,
        "middle",
    )
    p.section(42, 452, "MEASURED HUMAN DNA     /     15-BASE STRETCHES")
    p.text(
        42,
        490,
        f"Average fraction with low protection across {n} regions",
        26,
        INK,
        True,
    )
    for i, (label, k, color) in enumerate(
        [
            ("On the original molecules", "observed", TEAL),
            ("After shuffling each position", "shuffled", BLUE),
        ]
    ):
        y = 517 + i * 55
        value = 100 - 50 * (float(r[k + "_high"]) + float(r[k + "_low"]))
        p.text(44, y + 24, label, 20, INK)
        p.rect(374, y, 555, 31, BG, 5)
        p.rect(374, y, 555 * value / 15, 31, color, 5)
        p.text(1035, y + 25, f"{value:.1f}%", 25, color, True, "end")
    p.text(
        44,
        644,
        "Shuffling keeps every position total. It estimates what we would see if marks occurred independently.",
        18,
        MUTED,
    )
    p.text(
        44,
        670,
        "Bars show midpoints. Allowing all missing calls changes either percentage by less than 0.05 points.",
        16,
        MUTED,
    )
    return p.save()


def anchor():
    name = "14-11"
    r = single("residuals", region=name, control="anchor")
    with gzip.open(HERE / "results/within.csv.gz", "rt") as src:
        rows = [u for u in csv.DictReader(src) if u["region"] == name]
    match = int(r["n"]) - int(r["disagree"])
    title = "When one position is almost enough"
    p = Plot(
        title,
        "In region 14-11 position +43 agrees with a four-site rule on 61 of 62 held reads. The sole disagreement is on the reference version.",
        581,
    )
    p.section(42, 43, "MEASURED HUMAN DNA     /     REGION 14-11")
    p.text(42, 91, title, 36, INK, True)
    p.text(
        42,
        128,
        "Each column below is one check molecule. We sort the columns by outcome for readability.",
        19,
        MUTED,
    )
    p.dot(53, 170, 8, TEAL)
    p.text(72, 176, "Protected or high", 18, INK)
    p.dot(299, 170, 8, WHITE, MUTED)
    p.text(319, 176, "Accessible or low", 18, INK)
    p.rect(562, 159, 19, 21, "#FEE4DA", 3)
    p.text(596, 176, "The two labels disagree", 18, INK)
    for i, (group, key) in enumerate((("Reference", "ref"), ("Alternative", "alt"))):
        counts = [sum(int(a[key].split(":")[j]) for a in rows) for j in range(4)]
        cases = [(j // 2, j % 2) for j in (3, 2, 1, 0) for _ in range(counts[j])]
        y = 227 + i * 135
        p.text(43, y, group + " DNA", 21, INK, True)
        for j, label in enumerate(("Position +43", "At least 2 of 4 positions")):
            h = y + 36 + 35 * j
            p.text(45, h + 6, label, 18, MUTED)
            p.text(
                1066,
                h + 7,
                f"{sum(c[j] for c in cases)} / {len(cases)}",
                20,
                INK,
                True,
                "end",
            )
        for t, (a, b) in enumerate(cases):
            x = 307 + t * 21
            if a != b:
                p.rect(x - 10, y + 20, 20, 67, "#FEE4DA", 5)
            for j, v in enumerate((a, b)):
                p.dot(x, y + 36 + 35 * j, 7, TEAL if v else WHITE, TEAL if v else MUTED)
        if not i:
            p.line(42, 329, 1074, 329)
    p.rect(42, 465, 1034, 90, LIGHT, 10)
    p.text(
        62,
        503,
        f"The two labels agree on {match} of {r['n']} molecules.",
        24,
        INK,
        True,
    )
    p.text(
        62,
        532,
        "The span covers 15 DNA bases. Four positions could be read on every early molecule.",
        18,
        MUTED,
    )
    return p.save()


def rangeplot():
    title = "Could the direction flip?"
    p = Plot(
        title,
        "Observed changes are measured from linked calls. Single-position summaries force an increase in 14-11. In 7-14 those summaries also permit an increase even though protection decreased.",
        540,
    )
    p.section(42, 44, "MEASURED HUMAN DNA     /     TWO SHORT STRETCHES")
    p.text(42, 95, title, 37, INK, True)
    p.text(
        42,
        133,
        "Change in the fraction of high molecules, alternative minus reference, in percentage points.",
        19,
        MUTED,
    )
    p.line(48, 174, 103, 174, BLUE, 7)
    p.text(120, 180, "Range allowed by separate position totals", 18, INK)
    p.dot(635, 174, 9, RED)
    p.text(656, 180, "Measured on the same molecules", 18, INK)

    def axis(v):
        return 640 + v * 4.08

    for x in (-100, -50, 0, 50, 100):
        p.line(axis(x), 236, axis(x), 425, INK if not x else RULE, 1.7)
        p.text(axis(x), 223, "0" if not x else f"{x:+d}", 17, MUTED, False, "middle")
    for i, code in enumerate(("14-11", "7-14")):
        r = single("field", family="short", region=code)
        a, b = [float(r[k]) * 100 * int(r["sign"]) for k in ("site_low", "site_high")]
        value = 100 * float(r["lo"]) * int(r["sign"])
        y = 281 + 105 * i
        p.text(43, y - 3, code, 24, INK, True)
        p.text(
            43, y + 24, "Increase forced" if i == 0 else "Either direction", 17, MUTED
        )
        p.line(axis(a), y, axis(b), y, BLUE, 8)
        for x in (a, b):
            p.line(axis(x), y - 9, axis(x), y + 9, BLUE, 3)
            p.text(axis(x), y + 33, f"{x:+.1f}", 17, BLUE, True, "middle")
        p.dot(axis(value), y, 11, RED, WHITE)
        p.text(axis(value), y - 18, f"{value:+.1f}", 20, RED, True, "middle")
    p.text(
        42,
        476,
        "We keep every position count fixed within each DNA version and read orientation.",
        19,
        INK,
    )
    p.text(
        42,
        507,
        "The blue ranges show what becomes possible after losing the links. Sampling uncertainty is separate.",
        17,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    for draw in (marks, anchor, rangeplot):
        path = HERE / (draw.__name__ + ".svg")
        svg = draw()
        ElementTree.fromstring(svg)
        if args.write:
            path.write_text(svg, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != svg:
            raise ValueError(f"Stale {draw.__name__} figure")
