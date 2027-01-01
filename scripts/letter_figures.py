"""Read the saved tables and draw the paired outcomes and equal-cost screen."""

import argparse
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
    RULE,
    LIGHT,
)


def example():
    r = next(
        r
        for r in read("reserve", "letters")
        if r["window"] == "R01" and r["site"] == "923"
    )
    versions = ("wt", "first", "other")
    h = [[int(r[t + k]) for k in ("00", "01", "10", "11")] for t in versions]
    labels = ["Original A", "Replace with G", "Replace with T"]
    colors = [MUTED, TEAL, RED]
    n = int(r["matched"])
    a = [x[0] + x[3] for x in h]
    if n != 320 or any(sum(x) != n for x in h) or a != [89, 105, 206]:
        raise ValueError("Example changed")
    p = Plot(
        "Two substitutions at the same base",
        "SMFNet predictions in mouse region R01. At positions 889 and 912, G gives 105 agreements in 320 additional draws, T gives 206. Both protected and both accessible become more common.",
        635,
    )
    p.section(42, 41, "MODEL PREDICTIONS   /   MOUSE REGION R01")
    p.text(42, 92, "One base, two different predictions", 38, INK, True)
    p.text(
        42,
        129,
        "How often do sites 889 and 912 have the same state on a single molecule?",
        22,
        MUTED,
    )
    p.line(56, 192, 1062, 192, INK, 3)
    for x, caption, shade in [
        (169, "Read site 889", TEAL),
        (704, "Read site 912", TEAL),
        (961, "Edit base 923", RED),
    ]:
        p.text(x, 173, caption, 17, shade, True, "middle")
        p.dot(x, 192, 10, WHITE, shade)
        p.dot(x, 192, 5, shade)
    p.text(42, 241, "DNA at 923", 17, MUTED, True)
    p.text(305, 241, "Fraction with matching states", 17, MUTED, True)
    p.text(1064, 241, "Count", 17, MUTED, True, "end")
    for i, (col, label, k) in enumerate(zip(colors, labels, a, strict=True)):
        y = 274 + 61 * i
        p.text(42, y + 10, label, 23, INK, True)
        p.rect(305, y - 13, 466, 31, BG, 6)
        p.rect(305, y - 13, 466 * k / n, 31, col, 6)
        p.text(799, y + 11, f"{k / n:.1%}", 24, col, True)
        p.text(1064, y + 10, f"{k} of {n}", 22, INK, False, "end")
    p.rect(38, 446, 1044, 106, LIGHT, 10)
    p.text(
        62,
        484,
        f"T exceeds G by {100 * (a[2] - a[1]) / n:.1f} percentage points.",
        25,
        TEAL,
        True,
    )
    p.text(
        62,
        522,
        f"Both protected rose from {h[1][3]} to {h[2][3]} draws. Both accessible rose from {h[1][0]} to {h[2][0]}.",
        20,
        INK,
    )
    p.text(
        42,
        590,
        "The first 64 draws chose the pair. The bars use 320 additional draws for each version.",
        18,
        MUTED,
    )
    p.text(
        42,
        616,
        "Only the original DNA was measured. The edit effects have not been tested in cells.",
        18,
        MUTED,
    )
    return p.save()


def ambiguity():
    r = next(
        r
        for r in read("reserve", "letters")
        if r["window"] == "R01" and r["site"] == "923"
    )
    base = [
        [int(r[t + k]) for k in ("00", "01", "10", "11")] for t in ("first", "other")
    ]
    n = int(r["matched"])

    def arrange(h, high):
        _, b, c, d = h
        x, y = c + d, b + d
        joint = min(x, y) if high else max(x + y - n, 0)
        return [n - x - y + joint, y - joint, x - joint, joint]

    tables = [
        [arrange(base[0], True), arrange(base[1], False)],
        base,
        [arrange(base[0], False), arrange(base[1], True)],
    ]
    delta = [(b[0] + b[3]) - (a[0] + a[3]) for a, b in tables]
    p = Plot(
        "The same two site averages permit either answer",
        "The difference in T minus G agreement ranges from minus 8.44 to plus 60.31 points after removing the pairing. The linked predictions give plus 31.56 points.",
        496,
    )
    p.section(42, 41, "SAME SITE COUNTS   /   THREE WAYS TO PAIR THE CALLS")
    p.text(42, 92, "Which letter gives more agreement?", 36, INK, True)
    p.text(
        42,
        128,
        "Keep the exact totals at both sites. Only change which calls share a molecule.",
        21,
        MUTED,
    )
    for i, (pair, v, title) in enumerate(
        zip(
            tables,
            delta,
            ["Possible minimum", "Saved SMFNet draws", "Possible maximum"],
            strict=True,
        )
    ):
        x = 38 + i * 352
        p.rect(x, 159, 334, 210, LIGHT if i == 1 else BG, 10)
        p.text(x + 167, 195, title, 19, TEAL if i == 1 else MUTED, True, "middle")
        for k, (cells, name) in enumerate(zip(pair, ["G", "T"], strict=True)):
            same = cells[0] + cells[3]
            y = 237 + 37 * k
            p.text(x + 23, y, name, 19, INK, True)
            p.rect(x + 56, y - 16, 178, 18, WHITE, 4)
            p.rect(x + 56, y - 16, 178 * same / n, 18, [TEAL, RED][k], 4)
            p.text(x + 302, y, same, 19, INK, True, "end")
        p.line(x + 22, 294, x + 312, 294, RULE, 2)
        p.text(
            x + 167,
            337,
            f"{100 * v / n:+.1f} points",
            26,
            TEAL if i == 1 else INK,
            True,
            "middle",
        )
    p.text(
        42,
        412,
        "Each bar counts matching states out of 320. The difference is T minus G.",
        19,
        MUTED,
    )
    p.text(
        42,
        454,
        "The paired calls settle the direction. They do not identify the protein.",
        22,
        INK,
        True,
    )
    return p.save()


def efficiency():
    h = read("delivery", "triage")
    by = {(r["trial"], r["mode"]): r for r in h if r["group"] == "R"}
    p = Plot(
        "How many bases keep all their substitutions?",
        "At a similar budget, selecting entire bases kept 139 of 194 comparisons. Individual selection kept 108 or 119, depending on the 16-draw trial.",
        598,
    )
    p.section(42, 40, "SCREEN REPLAY   /   TEN MOUSE REGIONS")
    p.text(42, 93, "Keep the other letter in the comparison", 36, INK, True)
    p.text(
        42,
        130,
        "At 194 bases, we have at least two substitutions. How many keep every version?",
        21,
        MUTED,
    )
    labels = ["Select individual edits", "Select whole bases"]
    for i, t in enumerate(("first16", "last16")):
        y = 183 + 160 * i
        p.text(
            42,
            y,
            ["Trial using rows 1–16", "Trial using rows 49–64"][i],
            17,
            MUTED,
            True,
        )
        p.text(852, y, "Bases kept", 16, MUTED, True, "end")
        p.text(1064, y, "Draws needed", 16, MUTED, True, "end")
        for k, m in enumerate(("control", "base")):
            u = by[t, m]
            n = int(u["multi_kept"])
            j = y + 47 + 48 * k
            p.text(42, j, labels[k], 20, INK, k == 1)
            p.rect(321, j - 20, 406, 24, BG, 5)
            p.rect(321, j - 20, 406 * n / int(u["multi"]), 24, [MUTED, TEAL][k], 5)
            p.text(852, j, n, 23, [MUTED, TEAL][k], True, "end")
            p.text(1064, j, f"{int(u['draws']):,}", 20, INK, False, "end")
        p.line(42, y + 120, 1064, y + 120)
    p.text(
        42,
        511,
        "Whole bases preserved 31 more comparisons in the first trial and 20 in the second.",
        21,
        TEAL,
        True,
    )
    p.text(
        42,
        550,
        "Both plans try every substitution for 16 draws and extend selected versions to 192 draws.",
        18,
        MUTED,
    )
    p.text(
        42,
        577,
        "Full cost was 86,208 model draws. The two trials share later predictions.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, fn in [
        ("letters/example.svg", example),
        ("letters/ambiguity.svg", ambiguity),
        ("triage/coverage.svg", efficiency),
    ]:
        text = fn()
        ET.fromstring(text)
        dest = ROOT / name
        if args.write:
            dest.write_text(text, encoding="utf-8")
        elif dest.read_text(encoding="utf-8") != text:
            raise ValueError("Figure changed " + name)
        print("Verified", name)
