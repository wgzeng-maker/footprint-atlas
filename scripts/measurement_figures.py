"""Build the reporter comparisons deterministically from public result tables."""

import argparse
from reporter_figures import (
    ROOT,
    Plot,
    read,
    INK,
    MUTED,
    TEAL,
    LIGHT,
    BLUE,
    RED,
    RULE,
    BG,
    WHITE,
)

GOLD = "#EAB860"
PALE = "#E0EAF8"
NAVY = "#1E4564"


def subset(table, folder="mixtures", **keys):
    return [
        r for r in read(table, folder) if all(r[k] == str(v) for k, v in keys.items())
    ]


def one(*args, **keys):
    (r,) = subset(*args, **keys)
    return r


def diagram(p, x, y, colors, step=40):
    p.line(x - 25, y, x + step * (len(colors) - 1) + 25, y, MUTED, 3)
    for j, c in enumerate(colors):
        p.dot(x + j * step, y, 10, c, MUTED if c == WHITE else c)


def timing():
    rows = subset(
        "guess", series="main", design="b1_7sites", view="layout", early=120, late=2880
    )
    p = Plot(
        "Can a molecule reveal when it was collected?",
        "A selected seven-site K562 reporter. The promoter label distinguishes 2 and 48 hour molecules better than any rule using the TF calls. The direct chemical comparison loses this advantage. Each time gets equal weight.",
        955,
    )
    p.section(46, 44, "01    /    DOUGHTY ET AL.      •      SEVEN SITES, BACKGROUND 1")
    p.text(46, 97, "Which sample did this molecule come from?", 35, INK, True)
    p.text(
        46,
        134,
        "Percent correct if each time has equal odds and we draw one molecule.",
        22,
        MUTED,
    )
    p.rect(46, 164, 499, 147, BG, 11)
    p.rect(564, 164, 509, 147, LIGHT, 11)
    diagram(p, 87, 208, [BLUE, BLUE, WHITE, WHITE, BLUE, WHITE, BLUE], 38)
    p.text(509, 214, "128 layouts", 19, BLUE, True, "end")
    p.text(67, 257, "TF occupancy", 22, BLUE, True)
    p.text(67, 287, "Best lookup using all seven inferred calls", 18, MUTED)
    p.rect(587, 189, 105, 38, TEAL, 9)
    p.text(639, 215, "Active", 18, WHITE, True, "middle")
    p.rect(705, 189, 124, 38, WHITE, 9)
    p.text(767, 215, "Inactive", 18, TEAL, True, "middle")
    p.text(1040, 214, "2 labels", 19, TEAL, True, "end")
    p.text(587, 257, "Promoter state", 22, TEAL, True)
    p.text(587, 287, "Guess 48 h if active, otherwise 2 h", 18, MUTED)
    direct = subset(
        "time_edges",
        series="main",
        design="b1_7sites",
        method="gapped",
        cut=2,
        view="both",
        early=120,
        late=2880,
    )

    def at(s):
        return 288 + 3400 * (s - 0.5)

    def panel(offset, title, records, rep, first, second):
        p.section(46, 361 + offset, title)
        for t in (50, 55, 60, 65, 70):
            x = at(t / 100)
            p.line(x, 379 + offset, x, 546 + offset, RULE, 1.5)
            p.text(
                x,
                360 + offset,
                "50% chance" if t == 50 else f"{t}%",
                16,
                MUTED,
                False,
                "middle",
            )
        for i, r in enumerate(sorted(records, key=lambda r: r[rep])):
            y = 412 + 91 * i + offset
            p.text(48, y + 7, "Replicate " + r[rep], 21, INK, True)
            for off, field, color in ((-17, first, BLUE), (17, second, TEAL)):
                xx = at(float(r[field]))
                p.rect(288, y + off - 8, xx - 288, 16, color, 4)
                p.text(xx + 11, y + off + 7, f"{float(r[field]):.1%}", 19, color, True)

    panel(0, "INFERRED LABELS", rows, "test", "pattern", "promoter")
    p.line(46, 564, 1073, 564)
    p.text(46, 605, "Repeat with direct marks on complete reads", 24, INK, True)
    p.dot(57, 644, 10, BLUE)
    p.text(81, 650, "Both edges unmarked, per motif", 19, BLUE, True)
    p.dot(579, 644, 10, TEAL)
    p.text(603, 650, "At least two of three promoter marks", 19, TEAL, True)
    panel(334, "DIRECT MARKS", direct, "rep", "edges", "core")
    p.line(46, 891, 1073, 891)
    p.text(
        46,
        919,
        "Each time has different molecules. The promoter lead in both replicates disappears with direct marks.",
        17,
        MUTED,
    )
    p.text(
        46,
        943,
        "We picked this example after looking at the data. Other DNA backgrounds gave weaker results.",
        17,
        MUTED,
    )
    return p.save()


def spacing():
    rows = subset(
        "available",
        series="main",
        design="b0_6sites",
        level=1440,
        rule="flank",
        subset="two_bound",
    )
    p = Plot(
        "Competition for space changes the baseline",
        "With two occupied sites out of six, 5 of 15 possible pairs are neighbors. If three consecutive sites remain, 2 of 3 pairs are neighbors. On the measured reporter the mask-based expectation lies closer to observed adjacency.",
        728,
    )
    p.section(46, 44, "02    /    WHY THE ANNOTATION MATTERS")
    p.text(46, 97, "Two factors can look clustered by geometry alone", 33, INK, True)
    p.text(
        46,
        138,
        "Imagine choosing two positions at random among the available sites.",
        21,
        MUTED,
    )
    for j in range(2):
        x = 46 + 521 * j
        p.rect(x, 169, 507, 191, LIGHT if j else BG, 10)
        p.text(
            x + 21,
            205,
            ("Six sites available", "Only three sites available")[j],
            20,
            INK,
            True,
        )
        colors = [TEAL] * 6
        if j:
            p.rect(x + 255, 224, 223, 51, NAVY, 24)
            colors[3:] = ["#849FB5"] * 3
        diagram(p, x + 55, 250, colors, 76)
        if j:
            p.rect(x + 255, 225, 223, 50, NAVY, 24)
            p.text(x + 366, 256, "Nucleosome", 17, WHITE, True, "middle")
        p.text(
            x + 21,
            311,
            ("5 of 15 possible pairs", "2 of 3 possible pairs")[j],
            23,
            TEAL,
            True,
        )
        p.text(x + 21, 340, "put the two factors next to each other.", 18, MUTED)
    p.section(
        46, 409, "OBSERVED REPORTER    /    SIX SITES, TWO CALLED BOUND, 24 HOURS"
    )
    for x, name in ((795, "Replicate 1"), (988, "Replicate 2")):
        p.text(x, 453, name, 17, MUTED, True, "middle")
    for j, (label, field, color) in enumerate(
        (
            ("Choose among all six sites", "uniform", MUTED),
            ("Choose among sites left by the nucleosome calls", "available", BLUE),
            ("Actual fraction of neighboring TF pairs in the calls", "observed", TEAL),
        )
    ):
        y = 493 + 50 * j
        p.text(46, y, label, 19, INK, j == 2)
        for x, r in zip((795, 988), rows, strict=True):
            s = float(r[field])
            p.rect(x - 82, y - 16, 100, 16, RULE, 4)
            p.rect(x - 82, y - 16, s * 100, 16, color, 4)
            p.text(x + 27, y, f"{s:.1%}", 18, color, True)
    p.line(46, 626, 1073, 626)
    p.text(
        46,
        663,
        "The example at the top is illustrative. In the data each molecule has its own allowed positions.",
        18,
        MUTED,
    )
    p.text(
        46,
        695,
        "The same algorithm assigned TFs and nucleosomes. This comparison cannot establish direct TF attraction.",
        17,
        MUTED,
    )
    return p.save()


def counts():
    rows = subset("peaks", design="b2_8sites", rep=2)
    p = Plot(
        "Partial occupancy peaks in the middle",
        "In the second replicate the fraction with one to three factors peaks at two hours. Independent binding also gives a peak, but overstates the fraction.",
        674,
    )
    p.section(
        46,
        44,
        "03    /    DOUGHTY ET AL.      •      EIGHT SITES, BACKGROUND 2      •      REPLICATE 2",
    )
    p.text(46, 96, "A middle peak is easy to make", 36, INK, True)
    p.text(
        46,
        133,
        "Each bar shows the fraction of molecules assigned a particular number of bound factors.",
        20,
        MUTED,
    )
    for x, c, label in (
        (187, NAVY, "None"),
        (379, GOLD, "One to three"),
        (677, TEAL, "Four or more"),
    ):
        p.rect(x, 172, 18, 18, c, 3)
        p.text(x + 29, 188, label, 19, INK, True)

    def row(t, name):
        (a,) = [r for r in rows if r["minute"] == str(t) and r["model"] == name]
        return a

    for j, (label, t) in enumerate((("1 min", 1), ("2 h", 120), ("24 h", 1440))):
        y = 216 + j * 68
        r = row(t, "observed")
        p.text(46, y + 33, label, 24, INK, True)
        x = 187
        for k, color, fg in (
            ("zero", NAVY, WHITE),
            ("one_to_three", GOLD, INK),
            ("four_plus", TEAL, WHITE),
        ):
            val = float(r[k])
            p.rect(x, y, 866 * val, 49, color)
            if val > 0.08:
                p.text(x + 433 * val, y + 33, f"{val:.1%}", 20, fg, True, "middle")
            else:
                p.text(x + 866 * val + 7, y + 31, f"{val:.1%}", 16, INK, True)
            x += 866 * val
    p.rect(46, 438, 1027, 163, BG, 12)
    p.section(68, 474, "MOLECULES WITH ONE TO THREE FACTORS AT 2 HOURS")
    for j, (name, label, color) in enumerate(
        (
            ("observed", "Reported calls", TEAL),
            ("independent", "If sites bound independently", BLUE),
        )
    ):
        y = 512 + j * 48
        p.text(68, y + 8, label, 19, INK, True)
        v = float(row(120, name)["one_to_three"])
        p.rect(408, y - 9, 660 * v, 22, color, 4)
        p.text(418 + 660 * v, y + 9, f"{v:.1%}", 20, color, True)
    p.text(
        46,
        640,
        "The independent model matches each site's binding frequency. It misses how often the sites occur together.",
        17,
        MUTED,
    )
    return p.save()


def exposure():
    p = Plot(
        "The DNA segments respond differently to the comparisons",
        "Ranking by chemical marks downstream and between motifs. In the flavopiridol comparison one ranking is above chance, the other below.",
        690,
    )
    p.section(
        46,
        44,
        "04    /    TRANSCRIPTION AND EXPOSURE      •      SEVEN SITES, BACKGROUND 0",
    )
    p.text(46, 94, "Which region distinguishes the two samples?", 34, INK, True)
    p.text(
        46,
        134,
        "Compare one read from each group. How often does the first have more marks? Ties count half.",
        19,
        MUTED,
    )
    p.rect(46, 166, 1028, 80, BG, 11)
    for x, label, col in (
        (76, "Downstream of the start", TEAL),
        (589, "Between motifs", BLUE),
    ):
        p.dot(x, 206, 10, col)
        p.text(x + 24, 214, label, 21, INK, True)

    def at(v):
        return 628 + 2250 * (v - 0.5)

    for t in (40, 45, 50, 55, 60, 65):
        x = at(t / 100)
        p.line(x, 303, x, 554, MUTED if t == 50 else RULE, 2.5 if t == 50 else 1.2)
        p.text(x, 287, "50% chance" if t == 50 else f"{t}%", 16, MUTED, False, "middle")
    for i, (label, detail, key) in enumerate(
        (
            ("Dose", "High versus low", "dose"),
            ("α-amanitin", "Control versus 6 h", "alpha6"),
            ("Flavopiridol", "Control versus 90 min", "flavo90"),
        )
    ):
        r = one("decision", "exposure", contrast=key, method="gapped", mode="full")
        y = 344 + 85 * i
        p.text(47, y, label, 22, INK, True)
        p.text(47, y + 25, detail, 17, MUTED)
        a, b = (float(r[k + "_rank"]) for k in ("down", "gap"))
        p.line(at(a), y, at(b), y, MUTED, 2)
        for off, val, c in ((-1, b, BLUE), (1, a, TEAL)):
            p.dot(at(val), y, 10, c, WHITE)
            p.text(
                at(val) + off * 17,
                y + 6,
                f"{val:.1%}",
                18,
                c,
                True,
                "start" if off > 0 else "end",
            )
    p.line(46, 579, 1074, 579)
    p.text(
        46,
        618,
        "The dose comparison failed the original prediction that the gap between motifs would rank higher.",
        18,
        MUTED,
    )
    p.text(
        46,
        651,
        "Same DNA and two replicates per contrast. These ranks cannot identify the protein behind a mark.",
        18,
        MUTED,
    )
    return p.save()


def matched():
    p = Plot(
        "How much pattern detail should a match keep?",
        "Selected seven-motif reporter. Matching by count admits many different arrangements. For the same reporter, using every edge mark leaves the shorter time comparison vulnerable to reversal. Each line brackets the minimum over possible completions, without sampling uncertainty.",
        938,
    )
    p.section(46, 44, "05    /    DOUGHTY ET AL.      •      MEASURED CHEMICAL MARKS")
    p.text(46, 96, "When do two molecules count as a match?", 36, INK, True)
    p.text(
        46,
        134,
        "Each circle is a motif. A filled circle means both tested edges were unmarked.",
        22,
        MUTED,
    )
    p.rect(46, 165, 537, 193, BG, 12)
    p.rect(600, 165, 473, 193, LIGHT, 12)
    for i in range(7):
        p.text(199 + 49 * i, 200, str(i + 1), 17, MUTED, True, "middle")
    for y, caption, word in [(243, "2 hours", "1101111"), (302, "48 hours", "1111101")]:
        if not any(
            int(r["early" if y == 243 else "late"])
            for r in subset("matched_example", pattern=word)
        ):
            raise ValueError("Unseen example")
        p.text(66, y + 7, caption, 19, INK, True)
        diagram(p, 199, y, [BLUE if bit == "1" else WHITE for bit in word], 49)
        p.text(550, y + 6, "6", 19, BLUE, True, "middle")
    p.text(550, 200, "Total", 15, MUTED, True, "middle")
    row = one(
        "compression",
        series="main",
        design="b1_7sites",
        rep=2,
        method="gapped",
        coarse="count",
    )
    p.text(626, 204, "Same count, different positions", 22, TEAL, True)
    p.text(
        626, 248, f"{1 - float(row['retained']):.0%} of count matches", 31, INK, True
    )
    p.text(626, 283, "differ at one or more motifs.", 21, INK)
    p.text(626, 320, "Complete reads in replicate 2, primary mapping", 17, MUTED)
    p.text(46, 415, "How small could the promoter change be?", 30, INK, True)
    p.text(
        46,
        451,
        "We filled the missing marks in ways that favor the early sample. Values are percentage points.",
        20,
        MUTED,
    )
    p.text(46, 504, "Require a match on", 18, MUTED, True)
    for k, (series, caption) in enumerate(
        (("main", "2 to 48 hours"), ("control", "2 to 24 hours"))
    ):
        start = 321 + 390 * k
        p.text(start + 153, 504, caption, 22, INK, True, "middle")

        def xpos(t):
            return start + 19.0 * (t + 4)

        for t in (-4, 0, 4, 8, 12):
            x = xpos(t)
            p.line(x, 533, x, 733, INK if t == 0 else RULE, 2 if t == 0 else 1)
            p.text(x, 758, str(t).replace("-", "−"), 16, MUTED, False, "middle")
        for i, (view, label) in enumerate(
            (
                ("count", "Count unmarked"),
                ("both", "Which are unmarked"),
                ("individual", "All 14 edge calls"),
            )
        ):
            r = one("consistent_summary", series=series, view=view, exclude=0)
            low, high = 100 * float(r["lowest"]), 100 * float(r["reachable"])
            y = 559 + i * 74
            if not k:
                p.text(46, y + 6, label, 21, INK, True)
            col = RED if high < 0 else TEAL
            p.line(xpos(low), y, xpos(high), y, col, 6)
            p.dot(xpos(low), y, 5, col)
            p.dot(xpos(high), y, 5, WHITE, col)
            right = high < 5.5
            p.rect(
                xpos(high) + 10 if right else xpos(low) - 157, y - 14, 147, 27, WHITE
            )
            p.text(
                xpos(high) + 14 if right else xpos(low) - 14,
                y + 6,
                f"{low:+.2f} to {high:+.2f}".replace("-", "−"),
                18,
                col,
                True,
                "start" if right else "end",
            )
    p.line(46, 784, 1073, 784)
    p.dot(55, 821, 6, TEAL)
    p.text(74, 828, "Guaranteed lower limit", 19, INK, True)
    p.dot(369, 821, 6, WHITE, TEAL)
    p.text(388, 828, "Achievable example", 19, INK, True)
    p.text(1046, 828, "Red means a decrease is possible.", 18, RED, True, "end")
    p.text(
        46,
        870,
        "Each line brackets the smallest change across two replicates and two mappings of the same reads.",
        19,
        MUTED,
    )
    p.text(
        46,
        902,
        "Recorded calls stay fixed. These limits leave out sampling error and incorrect calls.",
        19,
        MUTED,
    )
    return p.save()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for name, drawing in (
        ("mixtures/time.svg", timing),
        ("mixtures/spacing.svg", spacing),
        ("mixtures/counts.svg", counts),
        ("exposure/perturbations.svg", exposure),
        ("mixtures/matched.svg", matched),
    ):
        path = ROOT / name
        text = drawing()
        if args.write:
            path.write_text(text, encoding="utf-8")
        if text != path.read_text(encoding="utf-8"):
            raise ValueError(f"Rebuild {name}")
    print("Five chemical and configuration figures checked.")


if __name__ == "__main__":
    main()
