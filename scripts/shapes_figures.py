"""Draw the molecule branches, exact alternatives and panel comparison from saved counts."""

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
    RED,
    BG,
    LIGHT,
    RULE,
)

sys.path.insert(0, str(ROOT))
from shapes.terminal import read, one  # noqa: E402

GOLD = "#985C0C"
PALE = "#FFF3DF"
AQUA = "#8BE7D3"
SOFT = "#E9F0F8"
MINT = "#CDECE3"


def pct(x):
    return f"{float(x):.1%}"


def pp(x):
    return f"{100 * float(x):+.2f}".replace("-", "−")


def head(p, label, title, subtitle):
    p.section(44, 43, label)
    p.text(44, 90, title, 35, INK, True)
    p.text(44, 128, subtitle, 20, MUTED)


def branch():
    s = one("within", window="R02", edit="G1404T", stage="combined")
    x, y = s["x"], s["y"]
    n = int(s["n"])
    p = Plot(
        "One predicted change inside two groups",
        "At site 1435 the protected group grows. Within that group, protection at site 1480 drops from 65.1 to 57.3 percent. The whole sample drops by 4.09 percentage points.",
        735,
    )
    head(
        p,
        "SMFNET   /   MOUSE R02     •     MODEL PREDICTIONS",
        "One DNA edit changes the mix of molecules",
        f"Group the draws by site {x}. Then ask how often site {y} is protected in each group.",
    )
    p.rect(44, 155, 1032, 78, INK, 10)
    p.text(68, 188, "G → T at position 1404", 23, WHITE, True)
    p.text(68, 216, f"{n:,} draws per sequence", 17, "#CCE5ED")
    x0 = 553
    p.line(470, 191, 1020, 191, "#94ADBE", 2)
    p.line(470, 197, 1020, 197, "#94ADBE", 2)
    for pos, label, c in [
        (1404, "Edit", AQUA),
        (int(x), "Group", WHITE),
        (int(y), "Readout", WHITE),
    ]:
        point = x0 + (pos - 1404) * 5.1
        p.dot(point, 194, 7, c)
        p.text(point, 181, label, 15, c, True, "middle")
        p.text(point, 221, str(pos), 15, c, True, "middle")
    p.line(560, 233, 560, 254, MUTED, 2)
    p.line(296, 254, 824, 254, MUTED, 2)
    groups = read("groups", edit="R02-G1404T", stage="extended")
    for r in groups:
        state = int(r["group"])
        left = 44 + 528 * state
        cx = left + 252
        p.line(cx, 254, cx, 275, MUTED, 2)
        p.dot(cx, 275, 4, MUTED)
        p.rect(left, 275, 504, 245, BG, 11)
        p.rect(left, 275, 504, 76, LIGHT if state else SOFT, 11)
        name = "protected" if state else "accessible"
        p.text(left + 22, 307, f"Site {x} is {name}", 22, INK, True)
        p.text(
            left + 22,
            335,
            f"Share of draws     {pct(int(r['orig_n']) / n)}  →  {pct(int(r['edit_n']) / n)}",
            18,
            MUTED,
        )
        p.text(left + 22, 384, f"Site {y} protected in this group", 19, INK, True)
        for j, (label, k, c) in enumerate(
            [("Original", "orig", BLUE), ("Edited", "changed", TEAL)]
        ):
            line = 417 + j * 33
            rate = float(r[k])
            p.text(left + 22, line, label, 18)
            p.rect(left + 112, line - 14, 273, 14, "#D9E4E8", 4)
            p.rect(left + 112, line - 14, rate * 273, 14, c, 4)
            p.text(left + 481, line, pct(rate), 19, c, True, "end")
        p.text(
            left + 22, 493, f"{pp(-float(r['drop']))} percentage points", 20, RED, True
        )
    p.text(44, 562, f"Change at site {y} across all draws", 22, INK, True)
    for k, label, x1 in (
        ("composition", "From group sizes", 44),
        ("within", "From rates inside groups", 421),
        ("dy", "Total change", 840),
    ):
        value = s[k]
        p.text(x1, 610, pp(value), 31, TEAL if float(value) > 0 else RED, True)
        p.text(x1, 639, label, 18, MUTED)
    for x1, sign in [(337, "+"), (754, "=")]:
        p.text(x1, 614, sign, 31, MUTED)
    p.line(44, 665, 1076, 665, RULE)
    p.text(
        44,
        702,
        "All changes are in percentage points. No edited molecules were measured in this study.",
        19,
        MUTED,
    )
    return p.save()


def alternatives():
    base = one("within", window="R02", edit="G1404T", stage="combined")
    data = read("completions")
    n = int(base["n"])
    x, y = map(lambda k: int(base[k]) + int(base["t11"]), ("t10", "t01"))
    p = Plot(
        "Keep both averages fixed and rearrange which two marks occur together",
        "Three ways of pairing the exact same site totals. The second-site rate in the protected group could decrease or increase. Only the middle panel shows the actual model draws.",
        675,
    )
    head(
        p,
        "MOLECULES   /   WHAT DOES THE EDITED PAIR ADD?",
        "Same two averages, opposite answers",
        f"In each panel, {x:,} of {n:,} draws have 1435 protected and {y:,} have 1480 protected.",
    )
    p.text(
        44,
        180,
        "How often is 1480 protected among the draws with 1435 protected?",
        23,
        INK,
        True,
    )
    for j, (r, label, c) in enumerate(
        zip(
            data,
            ("Fewest together", "SMFNet prediction", "Most together"),
            (GOLD, TEAL, GOLD),
            strict=True,
        )
    ):
        x1 = 44 + j * 350
        p.rect(x1, 204, 332, 310, LIGHT if j == 1 else PALE, 10)
        p.text(x1 + 20, 241, label, 21, c, True)
        both = int(r["n11"])
        if both + int(r["n10"]) != x or both + int(r["n01"]) != y:
            raise ValueError("Margins changed")
        p.text(x1 + 20, 288, pct(both / x), 34, INK, True)
        p.text(x1 + 20, 318, f"{both:,} of {x:,} in this group", 17, MUTED)
        left = x1 + 20
        # Area of each rectangle is proportional to one cell count.
        for group, denom, yes, bg in ((1, x, both, c), (0, n - x, y - both, MUTED)):
            w = 292 * denom / n
            p.rect(left, 339, w, 105, WHITE)
            p.rect(left, 444 - 105 * yes / denom, w, 105 * yes / denom, bg)
            left += w
        p.line(x1 + 20 + 292 * x / n, 338, x1 + 20 + 292 * x / n, 446, INK, 2)
        delta = both / x - float(base["before1"])
        p.text(
            x1 + 20,
            485,
            f"{pp(delta)} points vs original",
            18,
            RED if delta < 0 else TEAL,
            True,
        )
    p.text(
        44,
        553,
        "The left part of each box is the 1435 protected group. Filled area means 1480 is protected.",
        19,
        MUTED,
    )
    p.text(
        44,
        593,
        f"The original group rate was {pct(base['before1'])}. Only the middle panel uses the predicted pairing.",
        19,
        INK,
        True,
    )
    p.line(44, 616, 1076, 616)
    p.text(
        44,
        650,
        "The extremes are mathematical possibilities at fixed counts. Neither represents an extra model run.",
        18,
        MUTED,
    )
    return p.save()


def direction():
    p = Plot(
        "A smaller mutation panel can make responses look simpler",
        "In ten densely edited regions, one direction captures 88.7 percent of estimated signal. Subsampling to two edits raises this fraction to 97 percent. Removing R01 reduces the full estimate to 65.5 percent.",
        583,
    )
    head(
        p,
        "COMPRESSION   /   WHOLE PATTERNS",
        "Two edits can make a region look simple",
        "How much of the change across DNA versions follows one main direction in each region?",
    )

    def full(panel, group):
        return float(
            one("pooled", view="whole", guard="5", panel=panel, group=group)["one"]
        )

    def thin(group):
        return float(
            one("thin", view="whole", guard="5", edits="all", group=group)["fraction"]
        )

    cases = [
        ("100 W regions", "2 to 5 edits per region", full("W", "all"), None),
        ("10 R regions", "37 to 57 edits per region", full("R", "all"), thin("R")),
        ("9 R regions", "After leaving out R01", full("R", "no_R01"), thin("R_no_R01")),
    ]
    p.rect(44, 156, 1032, 48, BG, 6)
    p.dot(68, 180, 7, TEAL)
    p.text(87, 187, "All available single edits", 18)
    p.dot(437, 180, 7, WHITE, GOLD)
    p.text(455, 187, "All ways to keep just two edits per R region", 18)
    start, scale = 408, 623
    for i in range(5):
        x = start + i * scale / 4
        p.line(x, 231, x, 463, RULE, 1)
        p.text(x, 490, f"{25 * i}%", 16, MUTED, False, "middle")
    for j, (label, info, actual, subset) in enumerate(cases):
        y = 260 + 86 * j
        p.text(44, y, label, 21, INK, True)
        p.text(44, y + 24, info, 17, MUTED)
        a = start + actual * scale
        p.line(start, y, a, y, MINT, 8)
        p.dot(a, y, 9, TEAL)
        p.text(a - 16, y + 7, pct(actual), 19, TEAL, True, "end")
        if subset is not None:
            b = start + subset * scale
            p.line(a + 11, y, b - 10, y, "#BB944E", 2)
            p.dot(b, y, 8, WHITE, GOLD)
            p.text(b, y - 17, pct(subset), 18, GOLD, True, "middle")
    p.line(44, 511, 1076, 511)
    p.text(
        44,
        540,
        "First 64 draws fit the direction. The next 128 estimate its share of weighted squared change.",
        18,
        MUTED,
    )
    p.text(
        44,
        566,
        "R01 supplies most of the R signal. A large fraction does not establish a biological mechanism.",
        18,
        MUTED,
    )
    return p.save()


def measured():
    p = Plot(
        "Distance helps most. A separate forecast for each version has little effect.",
        "In each of two mouse libraries, accounting for distance added much more to prediction than either SMFNet feature. Forecasts of differences between strains added nearly zero bits per pair.",
        674,
    )
    head(
        p,
        "PUBLIC MOUSE DATA   /   B6 AND CAST     •     66 REGIONS",
        "Does the DNA version improve the forecast?",
        "Given both site totals, predict how often two marks appear on the same fragment.",
    )
    p.rect(44, 153, 1032, 56, BG, 8)
    for x, lib, c in [(71, "CII", TEAL), (260, "CI", BLUE)]:
        p.dot(x, 181, 7, c)
        p.text(x + 18, 188, "Library " + lib, 18, INK, True)
    p.text(
        442, 188, "Gain in bits per pair. Higher means a better forecast.", 18, MUTED
    )
    x0, scale = 464, 474
    for j in range(5):
        x = x0 + j * scale / 4
        p.line(x, 230, x, 514, RULE if j else MUTED, 1.4)
        p.text(x, 540, f"{j / 4:g}", 16, MUTED, False, "middle")
    for i, (a, b, text, desc) in enumerate(
        [
            (
                "spacing",
                "constant",
                "Distance between sites",
                "Added to a common pairing rate",
            ),
            (
                "common",
                "spacing",
                "Shared SMFNet prediction",
                "Added to the distance rule",
            ),
            (
                "specific",
                "common",
                "Version-specific prediction",
                "Added to both earlier features",
            ),
        ]
    ):
        y = 245 + i * 108
        p.text(44, y + 18, text, 22, INK, True)
        p.text(44, y + 49, desc, 18, MUTED)
        for j, (lib, c) in enumerate([("CII", TEAL), ("CI", BLUE)]):
            r = one(
                "spacing_scores",
                method=a,
                baseline=b,
                strict="0",
                library=lib,
                chrom="0",
            )
            dot, lo, hi = [x0 + scale * float(r[k]) for k in ("gain", "low", "high")]
            v = y + 12 + j * 30
            p.line(lo, v, hi, v, c, 3)
            if hi - lo > 12:
                for u in (lo, hi):
                    p.line(u, v - 6, u, v + 6, c, 2)
            p.dot(dot, v, 7, c)
            p.text(
                1075,
                v + 6,
                f"{float(r['gain']):+.4f}".replace("-", "−"),
                20,
                c,
                True,
                "end",
            )
    p.line(44, 563, 1076, 563)
    p.text(
        44,
        596,
        "Each rule was trained on the other library and other chromosomes. Lines span the middle 95%",
        18,
        MUTED,
    )
    p.text(
        44,
        622,
        "of region resamples with the rules held fixed. The last two intervals include zero.",
        18,
        MUTED,
    )
    p.text(
        44,
        652,
        "These natural DNA versions can differ at several bases. They do not test the R02 edit.",
        18,
        INK,
        True,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    for name, make in [
        ("branches", branch),
        ("alternatives", alternatives),
        ("panels", direction),
        ("mouse", measured),
    ]:
        text = make()
        ElementTree.fromstring(text)
        path = ROOT / "shapes" / (name + ".svg")
        if opts.write:
            path.write_text(text, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != text:
            raise ValueError(f"Figure differs from the source tables at {name}")
    print(
        "Checked the within-group example, alternative pairings, panels and measured forecasts."
    )


if __name__ == "__main__":
    main()
