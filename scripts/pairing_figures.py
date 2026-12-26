"""Draw the original-DNA shortlists and the independent conditional power calculation."""

import argparse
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
    read,
)


def rows(file, **filters):
    return [
        r for r in read(file, "pairing") if all(r[k] == v for k, v in filters.items())
    ]


def one(file, **filters):
    (item,) = rows(file, **filters)
    return item


def pairing():
    sample = one("links", rule="blind", window="W00", rank="1")
    p = Plot(
        "Identical percentages can come from different molecules",
        "Two toy pairs show how two positions can be protected on the same molecule or different molecules. "
        "In W00 the observed comparison is evenly split, but missing calls make a wide range possible.",
        718,
    )
    p.section(46, 45, "01   /   HOW TO READ A PAIR")
    p.text(46, 94, "Same percentages, different molecules", 37, INK, True)
    p.text(
        46,
        131,
        "At each position, one of the two molecules is protected. Where are the two protected marks?",
        19,
        MUTED,
    )
    for x, label, code in [
        (46, "Together", ("11", "00")),
        (572, "Split", ("10", "01")),
    ]:
        p.rect(x, 158, 500, 202, BG, 12)
        p.text(x + 26, 195, label, 23, INK, True)
        for i, name in enumerate(("Position A", "Position B")):
            p.text(x + 232 + i * 157, 222, name, 16, MUTED, False, "middle")
        for j, seq in enumerate(code):
            y = 258 + 51 * j
            p.text(x + 25, y + 6, f"Molecule {j + 1}", 18, MUTED)
            p.line(x + 166, y, x + 455, y, "#97ADB8", 3)
            for k, b in enumerate(seq):
                p.dot(x + 232 + k * 157, y, 13, TEAL if b == "1" else WHITE, TEAL)
    for i, label in enumerate(("Protected", "Accessible")):
        p.dot(63 + i * 182, 397, 9, TEAL if i == 0 else WHITE, TEAL)
        p.text(83 + i * 182, 403, label, 18, INK)
    p.text(1070, 403, "Illustration only", 17, MUTED, False, "end")
    p.line(46, 430, 1074, 430)
    p.section(
        46,
        470,
        f"MEASURED EXAMPLE   /   W00    ·    POSITIONS {sample['left']} AND {sample['right']}",
    )
    p.text(
        46,
        510,
        f"Only {sample['called']} of {sample['total']} molecules have both readings.",
        26,
        INK,
        True,
    )
    p.text(
        46,
        546,
        "Among comparisons that differ at both positions, how often are both marks on the same molecule?",
        18,
        MUTED,
    )

    def at(v):
        return 76 + 967 * float(sample[v])

    p.rect(76, 594, 967, 12, RULE, 6)
    p.rect(at("minimum"), 594, at("maximum") - at("minimum"), 12, "#9AD5C9", 6)
    for k in ("minimum", "measured", "maximum"):
        p.dot(at(k), 600, 9, INK if k == "measured" else TEAL)
        s = f"{float(sample[k]):.1%}"
        p.text(
            at(k),
            580,
            (s + " observed") if k == "measured" else s,
            18,
            INK,
            True,
            "middle",
        )
    p.text(76, 637, "0%", 15, MUTED, False, "middle")
    p.text(1043, 637, "100%", 15, MUTED, False, "middle")
    p.text(
        560,
        638,
        "Possible range if we fill in the missing calls",
        18,
        TEAL,
        True,
        "middle",
    )
    p.text(
        46,
        689,
        "This range holds recorded marks fixed. Sampling and measurement errors are separate uncertainties.",
        17,
        MUTED,
    )
    return p.save()


def nominations():
    panel = rows("links", rule="blind", window="W00")
    p = Plot(
        "A network with an unmeasured link",
        "Five nominated pairs in W00. The pair at 849 and 1014 has no joint readings. A dashed arc marks the gap.",
        770,
    )
    p.section(46, 45, "02   /   ORIGINAL MOUSE DNA     ·     W00")
    p.text(46, 93, "A high rank can hide a blind spot", 37, INK, True)
    p.text(
        46,
        131,
        "Five pairs where the two forecasts disagree most. Arcs connect positions on the same DNA window.",
        18,
        MUTED,
    )

    def pos(site):
        return 83 + 948 * (int(site) - 740) / 510

    p.rect(46, 158, 1028, 240, BG, 12)
    for z in range(750, 1250 + 1, 100):
        x = pos(z)
        p.line(x, 346, x, 355, MUTED, 1.3)
        p.text(x, 380, z, 16, MUTED, False, "middle")
    p.line(pos(740), 346, pos(1250), 346, MUTED, 2)
    # Number labels correspond to the table. The smaller arches are nested.
    for r in panel:
        a, b = pos(r["left"]), pos(r["right"])
        i = int(r["rank"])
        height = {1: 138, 2: 74, 3: 102, 4: 62, 5: 137}[i]
        col = RED if not int(r["support"]) else (BLUE if i in (1, 5) else TEAL)
        dash = ' stroke-dasharray="8,6"' if not int(r["support"]) else ""
        p.parts.append(
            f'<path d="M{a:.1f},346 Q{(a + b) / 2:.1f},{346 - 2 * height} {b:.1f},346" fill="none" stroke="{col}" stroke-width="3"{dash}/>'
        )
        for x in (a, b):
            p.dot(x, 346, 5.2, col, WHITE)
        x, y = (a + b) / 2, 346 - height
        p.dot(x, y, 16, col)
        p.text(x, y + 6, i, 17, WHITE, True, "middle")
    for label, x in (
        ("Rank", 72),
        ("Offsets", 171),
        ("Base", 422),
        ("With pair", 563),
        ("Both calls", 734),
        ("Observed", 924),
    ):
        p.text(x, 442, label, 17, MUTED, True)
    for i, r in enumerate(panel):
        y = 481 + i * 38
        color = INK if int(r["support"]) else RED
        if color == RED:
            p.rect(46, y - 26, 1028, 36, "#FFF1EB", 6)
        values = (
            r["rank"],
            r["left"] + " and " + r["right"],
            f"{float(r['base']):.1%}",
            f"{float(r['full']):.1%}",
            r["called"] + " of " + r["total"],
            f"{float(r['measured']):.1%}" if int(r["support"]) else "Unresolved",
        )
        for x, text in zip((82, 171, 422, 563, 734, 924), values, strict=True):
            p.text(x, y, text, 18, color, color == RED)
    p.line(46, 660, 1074, 660)
    p.text(
        46,
        699,
        "Arcs show which positions we compared. They do not establish physical contact.",
        19,
        INK,
        True,
    )
    p.text(
        46,
        735,
        "Percentages refer to the two-read comparison. The third pair had no reads with both calls.",
        18,
        MUTED,
    )
    return p.save()


def repeatability():
    control = dict(plan="rotated", scope="top")
    first = one("selection", **control, base="chosen_full", alternative="single_full")
    second = one("selection", **control, base="single_full", alternative="average_full")
    cheap = one("selection", **control, base="chosen_mid", alternative="average_full")
    p = Plot(
        "How much survives a different batch of draws?",
        "Top-five links rarely repeat exactly. Using another batch to estimate the score reduces the error. A fixed compromise on the selection batch is competitive.",
        757,
    )
    p.section(46, 45, "03   /   STABILITY OF THE SHORTLIST     ·     100 REGIONS")
    p.text(46, 92, "The five highest ranks keep changing", 36, INK, True)
    p.text(
        46,
        129,
        "Each batch has 64 saved predictions for the same DNA. How often does a top-five pair reappear?",
        19,
        MUTED,
    )
    p.rect(46, 154, 1028, 224, BG, 12)
    p.text(71, 190, "Allowed shift at each end", 17, INK, True)
    p.text(415, 190, "Either direction", 17, TEAL, True)
    p.text(696, 190, "Same direction", 17, BLUE, True)
    p.text(1024, 190, "Area*", 17, MUTED, True, "end")
    for i, r in enumerate(rows("nearby")):
        y = 224 + 39 * i
        p.text(70, y + 5, "Exact pair" if i == 0 else r["bases"] + " bases", 18)
        for start, k, c in [(343, "fraction", TEAL), (632, "same_fraction", BLUE)]:
            x = float(r[k])
            p.rect(start, y - 10, 158, 16, RULE, 5)
            p.rect(start, y - 10, 158 * x, 16, c, 5)
            p.text(start + 174, y + 5, f"{x:.1%}", 17, c, True)
        p.text(1024, y + 5, f"{float(r['reference']):.2%}", 17, MUTED, False, "end")
    p.text(
        46,
        409,
        "* Share of all eligible pairs close enough to a later pick, averaged across regions.",
        17,
        MUTED,
    )
    p.section(
        46, 462, "ERROR ON THE ORIGINAL MEASURED MOLECULES     /     LOWER IS BETTER"
    )
    labels = [
        ("Choose and score", "Same 64 draws", first["before"]),
        ("Score separately", "Another 64 draws", first["after"]),
        ("Average forecasts", "Two other sets of 64", second["after"]),
    ]
    for i, (name, detail, n) in enumerate(labels):
        x = 46 + i * 350
        p.rect(x, 485, 328, 137, LIGHT if i == 1 else BG, 10)
        p.text(x + 20, 519, name, 21, INK, True)
        p.text(x + 20, 551, detail, 17, MUTED)
        p.text(x + 20, 598, f"{float(n):.4f}", 33, TEAL if i == 1 else INK, True)
    p.text(
        46,
        670,
        f"A simple midpoint on the first batch also did well ({float(cheap['before']):.4f}).",
        22,
        INK,
        True,
    )
    p.text(
        46,
        708,
        "These comparisons reuse the same windows. A later batch changes the estimated score,",
        18,
        MUTED,
    )
    p.text(
        46,
        734,
        "while the chosen positions stay fixed. There are no measurements of the simulated edits.",
        18,
        MUTED,
    )
    return p.save()


def power():
    p = Plot(
        "How often could the best test detect the exact forecast?",
        "At five percent false positives the best test has about 78 percent power allowing site shifts, 15.7 percent once site totals are fixed and five percent with pair totals also fixed.",
        672,
    )
    p.section(
        46,
        45,
        "04   /   TWO NATURAL DNA VERSIONS    ·    66 REGIONS    ·    FOUR SHARED POSITIONS",
    )
    p.text(46, 95, "Could the experiment tell the difference?", 35, INK, True)
    p.text(
        46,
        136,
        "Suppose the predicted change between mouse strains is exactly right.",
        21,
        INK,
    )
    p.text(
        46,
        168,
        "How often could the best test detect it, allowing 5% false positives?",
        21,
        INK,
    )
    x0 = 465
    width = 540
    for v in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + width * v
        p.text(x, 225, f"{v:.0%}", 16, MUTED, False, "middle")
        p.line(x, 241, x, 487, RULE)
    for i, (name, sub, mode) in enumerate(
        [
            ("All four-site changes", "Individual sites can contribute", "total"),
            ("Beyond individual sites", "Site totals are held fixed", "site"),
            ("Beyond all pairs", "Site and pair totals are fixed", "pair"),
        ]
    ):
        y = 275 + 85 * i
        path = "proof" if mode == "pair" else "reverse"
        r = one(path, condition=mode, library="pooled")
        prob = int(r["lower" if mode == "pair" else "power_low"]) / int(r["units"])
        color = TEAL if i == 1 else (MUTED if i == 2 else BLUE)
        p.text(46, y - 1, name, 21, INK, True)
        p.text(46, y + 26, sub, 17, MUTED)
        p.rect(x0, y - 13, prob * width, 30, color, 5)
        p.text(x0 + prob * width + 15, y + 10, f"{prob:.1%}", 20, color, True)
    x = x0 + 0.05 * width
    p.parts.append(
        f'<path d="M{x},238 V483" stroke="{RED}" stroke-width="2.5" stroke-dasharray="6,5"/>'
    )
    p.text(x + 12, 508, "5% by chance", 16, RED, True)
    p.rect(46, 534, 1028, 105, LIGHT, 10)
    p.text(
        68,
        571,
        "The observed comparison did not establish the predicted change.",
        22,
        INK,
        True,
    )
    p.text(
        68,
        603,
        "These are best-case chances of detection given the recorded totals and the stated assumptions.",
        18,
        MUTED,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for key, fn in (
        ("pairing", pairing),
        ("nominations", nominations),
        ("repeatability", repeatability),
        ("power", power),
    ):
        text = fn()
        dest = ROOT / "pairing" / f"{key}.svg"
        if args.write:
            dest.write_text(text, encoding="utf-8")
        if dest.read_text(encoding="utf-8") != text:
            raise ValueError("Figure changed: " + key)
        print(dest.name, "checked")


if __name__ == "__main__":
    main()
