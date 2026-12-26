"""Render the edit, ranking, control and review-budget checks from their tables."""

import argparse
from collections import Counter
import csv
import gzip
import sys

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
)

sys.path.insert(0, str(ROOT))
from association.terminal import read, one  # noqa: E402
from footprint_atlas.association_view import detail, FIELDS  # noqa: E402

GOLD = "#8F5C04"
MAUVE = "#65479F"


def probes(edit):
    return [detail([int(r[k]) for k in FIELDS]) for r in read("highlights", edit=edit)]


def example():
    edit = "W13-G913T"
    record = one("panel", edit=edit)
    nominated = probes(edit)
    p = Plot(
        "One edit, five changes in predicted pairing",
        "In W13 the five highest-ranked nonoverlapping changes span the prediction window. Pair 604 and 1261 changes sign between later batches. Pair 837 and 939 retains its sign.",
        838,
    )
    p.section(
        44,
        44,
        "01    /    MODEL PREDICTIONS     ·     W13     ·     G TO T AT POSITION 913",
    )
    p.text(44, 94, "Do the same links show up again?", 38, INK, True)
    p.text(
        44,
        131,
        "Each arc joins two positions chosen in the first 64 draws. We kept those positions fixed for both checks.",
        18,
        MUTED,
    )
    p.rect(42, 157, 1035, 231, BG, 12)

    def xpos(t):
        return 68 + (t - 512) * 982 / 1024

    v = 342
    with gzip.open(
        ROOT / "footprint_atlas" / "mouse.csv.gz", "rt", encoding="ascii"
    ) as f:
        data = next(row for row in csv.DictReader(f) if row["window"] == "W13")
    pos = list(map(int, data["sites"].split("|")))
    for j in pos:
        if abs(j - 913) > 5:
            p.line(xpos(j), v - 8, xpos(j), v + 9, "#7795A4", 2)
    p.line(68, v, 1050, v, "#7795A4", 2)
    colors = [BLUE, RED, MAUVE, GOLD, TEAL]
    for idx, (h, c, cent) in enumerate(
        zip((142, 101, 72, 50, 35), colors, nominated, strict=True)
    ):
        a, b = xpos(cent["left"]), xpos(cent["right"])
        # Cubic Bezier has its midpoint at height 0.75 times the control ordinate.
        p.parts.append(
            f'<path d="M {a:.1f} {v} C {a:.1f} {v - 4 * h / 3:.1f}, {b:.1f} {v - 4 * h / 3:.1f}, {b:.1f} {v}" fill="none" stroke="{c}" stroke-width="3"/>'
        )
        for x in (a, b):
            p.dot(x, v, 4, c)
        t = 0.72 if idx == 3 else 0.5
        x = a + (b - a) * t * t * (3 - 2 * t)
        y = v - 4 * h * t * (1 - t)
        p.dot(x, y, 13, c)
        p.text(x, y + 5, idx + 1, 15, WHITE, True, "middle")
    x = xpos(913)
    p.parts.append(f'<path d="M{x:.1f} 348 l-6 11 h12 z" fill="{INK}"/>')
    for base, s in ((512, "512"), (913, "913   edit"), (1535, "1,535")):
        p.text(xpos(base), 378, s, 16, INK, base == 913, "middle")
    p.text(66, 185, f"{record['retained']} sites after the five-base guard", 16, MUTED)
    for x, k, align in [
        (102, "Pair", "start"),
        (354, "Pilot", "end"),
        (500, "Check 1", "end"),
        (643, "Check 2", "end"),
        (848, "Direction", "end"),
        (1058, "Original reads", "end"),
    ]:
        p.text(x, 430, k, 17, MUTED, True, align)
    for i, (q, c) in enumerate(zip(nominated, colors, strict=True)):
        y = 468 + 43 * i
        if i in (1, 4):
            p.rect(42, y - 28, 1035, 41, LIGHT if i == 4 else "#FDF0EB", 6)
        p.dot(68, y - 7, 12, c)
        p.text(68, y - 2, i + 1, 14, WHITE, True, "middle")
        p.text(102, y, f"{q['left']} / {q['right']}", 19, INK, True)
        for x, k in ((354, "pilot"), (500, "second"), (643, "third")):
            p.text(
                x, y, f"{q[k] * 100:+.1f}", 21, c if i in (1, 4) else INK, True, "end"
            )
        p.text(
            848,
            y,
            "Both agree" if q["direction"] == "both follow" else "Mixed",
            18,
            c if i in (1, 4) else INK,
            True,
            "end",
        )
        p.text(
            1058,
            y,
            f"{q['original_called']} / {q['original_total']}",
            18,
            MUTED,
            False,
            "end",
        )
    p.line(45, 673, 1074, 673)
    p.text(
        45,
        706,
        "Values are shifts in pairing, in percentage points. Each column uses 64 draws per DNA version.",
        18,
        INK,
    )
    p.text(
        45,
        740,
        "Original reads count measured molecules with both positions recorded. Edited DNA was never measured here.",
        17,
        MUTED,
    )
    p.text(
        45,
        789,
        "Two later batches agreed on link 5. They disagreed on link 2.",
        23,
        INK,
        True,
    )
    return p.save()


def selected():
    p = Plot(
        "A large first estimate usually shrinks",
        "For 303 single edits the weighted selected shift of 19.3 points fell to 2.3 points on later draws. Most highlighted links failed to repeat in both later batches.",
        726,
    )
    q = one("leaders", role="primary")
    p.section(
        44, 44, "02    /    SELECTION    ·    303 SINGLE SUBSTITUTIONS IN 100 REGIONS"
    )
    p.text(44, 96, "The first look overstates the effect", 37, INK, True)
    p.text(
        44,
        134,
        "Per edit, choose the pair with the largest early contrast. Measure that same pair again in the original direction.",
        17,
        MUTED,
    )
    x0 = 307
    for j, (tag, k, c) in enumerate(
        [("At selection", "pilot", BLUE), ("On later draws", "retained", TEAL)]
    ):
        y = 199 + 74 * j
        p.text(44, y + 7, tag, 21, INK, True)
        width = 32 * float(q[k]) * 100
        p.rect(x0, y - 16, width, 32, c, 5)
        p.text(x0 + width + 14, y + 7, f"{100 * float(q[k]):.1f} pts", 21, c, True)
    p.text(
        44,
        333,
        "Weighted averages of predicted changes in pairing. One pair per edit. The two later batches each contain 64 draws.",
        16,
        MUTED,
    )
    p.line(44, 365, 1072, 365)
    counts = Counter(
        detail([int(r[k]) for k in FIELDS])["direction"]
        for r in read("highlights")
        if r["edit"].startswith("W") and "+" not in r["edit"]
    )
    total = sum(counts.values())
    p.text(44, 413, "Now keep up to five pairs per edit", 26, INK, True)
    p.text(
        44,
        447,
        f"Of {total:,} links, how often did both later batches move in the pilot direction?",
        18,
        MUTED,
    )
    x = 46
    labels = (
        ("both follow", "Both agree", TEAL),
        ("disagree", "Checks disagree", BLUE),
        ("includes a tie", "At least one tie", "#607586"),
        ("both reverse", "Both reverse", RED),
    )
    for k, _, c in labels:
        width = 1028 * counts[k] / total
        p.rect(x, 477, width - 2, 52, c, 2)
        p.text(x + width / 2, 511, counts[k], 21, WHITE, True, "middle")
        x += width
    for j, (k, s, c) in enumerate(labels):
        x = 46 + 259 * j
        p.rect(x, 567, 14, 14, c, 2)
        p.text(x + 23, 581, s, 18, INK, True)
        p.text(x + 23, 613, f"{counts[k] / total:.1%}", 20, c, True)
    p.text(
        46,
        676,
        "These links share draws and positions. Agreement is a useful warning check. It cannot establish binding.",
        18,
        MUTED,
    )
    return p.save()


def controlled():
    p = Plot(
        "The difference depends on a few windows",
        "In 61 CTCF windows, 42 differences favor the motif change. The top five account for 96 percent of the net difference.",
        727,
    )
    r = one("matched", panel="central", scope="clean", guard="5", recorded="0")
    rows = read("matched_regions", panel="central", guard="5", clean="1", recorded="0")
    influence = one("concentration", view="central_5", test="lead_outside")
    p.section(
        44, 44, "03    /    MATCHED SUBSTITUTIONS     ·     CTCF SEQUENCE MATCHES"
    )
    p.text(44, 94, "Five regions carry most of the difference", 36, INK, True)
    p.text(
        44,
        132,
        "We compared the same base change inside a motif match and upstream, using identical readout positions.",
        18,
        MUTED,
    )
    scale = sum(float(o["weight"]) for o in rows)
    values = sorted(
        ((float(o["lead"]) - float(o["outside"])) * 1e4 / scale for o in rows),
        reverse=True,
    )
    p.text(
        44,
        195,
        "Each bar is one region’s contribution to the pooled difference",
        19,
        INK,
        True,
    )
    x0 = 62
    y0 = 397
    for j, v in enumerate(values):
        x = x0 + j * 16.55
        h = 76 * abs(v)
        p.rect(
            x,
            y0 - h if v > 0 else y0,
            12,
            max(0.4, h),
            TEAL if j < 5 else BLUE if v > 0 else RED,
            1,
        )
    p.line(x0 - 4, y0, 1074, y0, MUTED, 1)
    p.text(1058, 258, "Motif change larger", 18, BLUE, True, "end")
    p.text(59, 449, "Upstream change larger", 18, RED, True)
    p.text(
        210,
        298,
        f"First five = {float(influence['net5']):.0%} of the net contrast",
        20,
        TEAL,
        True,
    )
    p.line(200, 293, 145, 293, TEAL, 1.8)
    for j, (k, num, label) in enumerate(
        [
            (
                f"All {r['windows']} regions",
                r["difference"],
                f"{r['wins']} favor the motif change",
            ),
            ("Omit the largest five", influence["omit5"], "56 regions left"),
            ("Omit the largest ten", influence["omit10"], "51 regions left"),
        ]
    ):
        x = 44 + j * 347
        p.rect(x, 497, 333, 129, BG, 8)
        p.text(x + 18, 528, k, 17, INK, True)
        p.text(
            x + 18, 572, f"{float(num):+.2f}", 30, TEAL if float(num) > 0 else RED, True
        )
        p.text(x + 18, 606, label, 16, MUTED)
    p.text(
        46,
        662,
        "Values are differences in weighted squared changes, in squared percentage points. Cuts use the largest positive",
        17,
        MUTED,
    )
    p.text(
        46,
        691,
        "contributions after seeing the results. They show sensitivity to the regions in the sample.",
        17,
        MUTED,
    )
    return p.save()


def budget():
    p = Plot(
        "Which edits are worth a closer look?",
        "Keep one of the single substitutions per W region. Estimated shares were 71 percent with a site pilot and 69 percent from the original motif score alone. Pilot costs differ greatly.",
        677,
    )
    p.section(44, 44, "04    /    A FIXED REVIEW BUDGET     ·     100 OF 303 EDITS")
    p.text(44, 96, "Which edits are worth a closer look?", 37, INK, True)
    p.text(
        44,
        132,
        "Keep one single-letter change per region. Measure its pairing signal on 128 separate predictions per version.",
        18,
        MUTED,
    )
    p.text(46, 200, "How we picked an edit", 18, INK, True)
    p.text(390, 200, "Share of estimated signal retained", 18, INK, True)
    p.text(1064, 200, "Draws needed", 18, INK, True, "end")
    p.line(44, 217, 1076, 217)
    for j, (k, title, cost, c) in enumerate(
        (
            ("uniform", "Random choice", "sequence", MUTED),
            ("original", "Original CTCF motif score", "sequence", BLUE),
            ("sites16", "Site shifts, 16 pilot draws", "sites16", TEAL),
            ("sites", "Site shifts, 64 pilot draws", "sites", TEAL),
            ("mean_d", "Pair shifts, 64 pilot draws", "sites", MAUVE),
        )
    ):
        r = (
            one("screen", method=k)
            if k in ("uniform", "mean_d")
            else one("challenge", method=k, rotation="0", view="all")
        )
        q = float(r["share"])
        total = int(one("cost", method=cost)["draws"])
        y = 257 + j * 54
        p.text(47, y + 6, title, 19, INK)
        p.rect(390, y - 11, 440, 22, BG, 3)
        p.rect(390, y - 11, 440 * q, 22, c, 3)
        p.text(855, y + 6, f"{q:.1%}", 19, c, True, "end")
        p.text(1064, y + 6, f"{total:,}", 19, INK, True, "end")
    p.rect(44, 521, 1032, 88, LIGHT, 10)
    p.text(
        66,
        556,
        "Pilot plus follow-up nearly costs as much as checking all 303 edits.",
        21,
        TEAL,
        True,
    )
    p.text(
        66,
        586,
        "With 64 pilot draws the total is 51,392. Checking all edits with 128 draws per version takes 51,584.",
        17,
        INK,
    )
    p.text(
        45,
        648,
        "Costs are hypothetical. The share is a weighted estimate from saved predictions. It is not a detection rate.",
        17,
        MUTED,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for k, fn in (
        ("example", example),
        ("selection", selected),
        ("concentration", controlled),
        ("budget", budget),
    ):
        path = ROOT / "association" / (k + ".svg")
        text = fn()
        if args.write:
            path.write_text(text, encoding="utf-8")
        if path.read_text(encoding="utf-8") != text:
            raise ValueError(k)
        print(k, "verified")


if __name__ == "__main__":
    main()
