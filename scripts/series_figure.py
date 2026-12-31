"""Build a measured example of a missed overlap at known site totals."""

import argparse
import csv
import gzip
from xml.etree import ElementTree as ET
from reporter_figures import ROOT, Plot, BLUE, TEAL, INK, RED, MUTED, BG, RULE, WHITE

FOLDER = ROOT / "series"


def draw():
    with gzip.open(
        FOLDER / "results/hidden.csv.gz", "rt", encoding="ascii", newline=""
    ) as f:
        (r,) = (
            x
            for x in csv.DictReader(f)
            if (x["where"], x["background"], x["block"], x["sample"])
            == ("changed", "B1", "2", "main2")
        )
    n = int(r["reads"])
    left, right, both = [round(float(r[k]) * n) for k in ("left", "right", "observed")]
    p = Plot(
        "A narrower range misses the measured overlap",
        f"Of {n} reads with both sites readable, {left} were unmarked on the left, {right} on the right and {both} at both positions. Nine other DNA versions narrow the range too far.",
        544,
    )
    p.section(
        42,
        40,
        "HUMAN REPORTERS     /     BACKGROUND 1     /     BLOCK 2     /     8 HOURS",
    )
    p.text(42, 91, "How often are both sites unmarked?", 34, INK, True)
    p.text(
        43,
        128,
        f"Out of {n:,} readable records, {left:,} were unmarked on the left and {right:,} on the right.",
        21,
    )
    p.text(
        43,
        159,
        "We kept those two counts and hid how many records belonged to both groups.",
        20,
        MUTED,
    )
    p.rect(40, 182, 1040, 274, BG, 14)

    def pos(x):
        return 335 + 72 * (float(x) * 100 - 80)

    truth = pos(r["observed"])
    for tick in range(80, 89, 2):
        x = pos(tick / 100)
        p.line(x, 245, x, 404, RULE, 1)
        p.text(x, 434, str(tick) + "%", 17, MUTED, False, "middle")
    caption = f"Measured    {both:,} of {n:,}    ({100 * float(r['observed']):.2f}%)"
    p.text(truth, 222, caption, 20, RED, True, "middle")
    for y, k, label, color in (
        (276, "free", "Two site counts", BLUE),
        (368, "shared", "Add nine versions", TEAL),
    ):
        lo, hi = (float(r[k + suffix]) for suffix in ("_lo", "_hi"))
        a, b = pos(lo), pos(hi)
        p.text(62, y - 3, label, 21, INK, True)
        p.text(62, y + 25, f"{100 * lo:.2f}% to {100 * hi:.2f}%", 18, MUTED)
        p.rect(a, y - 10, b - a, 20, color, 8)
        p.dot(a, y, 4, WHITE)
        p.dot(b, y, 4, WHITE)
    p.line(truth, 235, truth, 400, RED, 3)
    for y in (276, 368):
        p.dot(truth, y, 8, RED, WHITE)
    p.text(
        43,
        493,
        "The smaller range missed the measured overlap in 18 of 72 comparisons.",
        23,
        INK,
        True,
    )
    p.text(
        43,
        523,
        "One example from the second main sample. Missing readings are excluded from these counts.",
        17,
        MUTED,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    svg = draw()
    ET.fromstring(svg)
    dest = FOLDER / "hidden.svg"
    if a.write:
        dest.write_text(svg, encoding="utf-8")
    elif dest.read_text(encoding="utf-8") != svg:
        raise ValueError("Hidden example changed")
    print("Verified the measured example")


if __name__ == "__main__":
    main()
