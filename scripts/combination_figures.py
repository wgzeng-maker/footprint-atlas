"""Illustrate the model's arithmetic and predictions on the two separate panels."""

import argparse
import csv
import gzip
import json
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
)

HERE = ROOT / "combinations"


def center(p, x, y, text, size=18, color=INK, bold=False):
    p.text(x, y, text, size, color, bold, "middle")


def group():
    with gzip.open(HERE / "results/w.json.gz", "rt", encoding="ascii") as inp:
        w = next(r for r in json.load(inp)["windows"] if r["window"] == "W04")
    c = next(x for x in w["combinations"] if "check" in x)
    assert (
        c["motif"]
        and c["rules"][1]["sites"] == [1169, 1246]
        and c["changes"] == [1211, 1216]
    )
    assert w["motifs"][c["first"]]["start"] == 1202
    table = [
        [a + b for a, b in zip(u, v, strict=True)]
        for u, v in zip(*c["check"]["tables"], strict=True)
    ]
    counts = [row[0] for row in table]
    title = "Either edit nearly removes the same group"
    p = Plot(
        title,
        "Saved predictions at W04. Out of 128 predictions per version, both marks were accessible on 84 original molecules, zero and one for the singles, and zero for both edits together.",
        784,
    )
    p.section(42, 42, "MOUSE   /   W04      •      SAVED SMFNET PREDICTIONS")
    p.text(42, 90, title, 35, INK, True)
    p.text(
        42,
        125,
        "Count molecules where the two blue positions are both accessible.",
        21,
        MUTED,
    )

    def X(k):
        return 130 + (k - 1169) * 11

    p.line(60, 218, 1060, 218, INK, 4)
    p.rect(X(1202) - 5.5, 206, 209, 24, LIGHT, 5)
    for v in (1169, 1246):
        p.dot(X(v), 218, 10, BLUE, WHITE)
        center(p, X(v), 190, f"Readout {v}", 18, BLUE, True)
    for k, v, sig in [(1211, c["first"], -1), (1216, c["second"], 1)]:
        p.line(X(k), 189, X(k), 218, RED, 2.5)
        p.dot(X(k), 218, 8, RED, WHITE)
        p.text(X(k) + sig * 7, 180, v, 18, RED, True, "start" if sig == 1 else "end")
    center(p, X(1211), 254, "Predicted CTCF match", 17, TEAL, True)
    p.line(42, 280, 1078, 280)
    p.section(42, 316, "ONE DOT PER PREDICTION    /    128 PER SEQUENCE")
    for x, col, label in [
        (690, TEAL, "Both accessible"),
        (901, "#cfdbdf", "Other patterns"),
    ]:
        p.dot(x, 310, 6, col)
        p.text(x + 15, 316, label, 17, MUTED)
    titles = ("Original", c["first"], c["second"], "Both edits")
    for ix, n in enumerate(counts):
        x = 170 + ix * 260
        center(p, x, 372, titles[ix], 21, INK, True)
        for t in range(128):
            p.dot(
                x + 12.5 * (t % 16 - 7.5),
                400 + 12.5 * (t // 16),
                5.1,
                TEAL if t < n else "#d4dfe2",
            )
        center(p, x, 539, f"{n} of 128", 25, TEAL if n else INK, True)
        center(p, x, 568, f"{n / 128:.1%}", 19, MUTED)
    p.rect(42, 596, 1036, 114, BG, 12)
    p.text(70, 634, "Adding the two drops", 18, MUTED, True)
    z = counts[1] + counts[2] - counts[0]
    p.text(
        70, 679, f"{counts[1]} + {counts[2]} − {counts[0]} = −{abs(z)}", 30, RED, True
    )
    p.line(459, 615, 459, 692, RULE, 2)
    p.text(490, 638, "A count cannot go below zero.", 22, INK, True)
    p.text(490, 673, "The double prediction is already at that floor.", 20, MUTED)
    p.text(
        42,
        752,
        "Dots are grouped by outcome. The edited sequences have no matching experimental reads here.",
        18,
        MUTED,
    )
    return p.save()


def gain():
    with (HERE / "results/equal.csv").open(encoding="ascii", newline="") as f:
        table = {
            (r["panel"], r["band"]): r
            for r in csv.DictReader(f)
            if r["method"] == "matched_odds" and r["subset"] == "full"
        }
    title = "How much do the edited links help?"
    p = Plot(
        title,
        "Percentage reduction in mean squared error with identical site averages. In eight selected examples it was 9.1% overall and 24.7% near both edits. In forty other examples it was 0.8% overall.",
        710,
    )
    p.section(42, 42, "48 SAVED DOUBLE EDITS    /    SAME POSITION FREQUENCIES")
    p.text(42, 90, title, 36, INK, True)
    p.text(
        42,
        129,
        "Both forecasts get the same site averages. Only the way they pair marks differs.",
        20,
        MUTED,
    )
    p.text(
        42,
        157,
        "The bars show the drop in squared prediction error relative to keeping the original pairing odds.",
        19,
        MUTED,
    )
    for x, col, label in [
        (42, TEAL, "8 doubles in one predicted motif per region"),
        (580, BLUE, "40 doubles from the other panel"),
    ]:
        p.rect(x, 194, 15, 15, col, 3)
        p.text(x + 24, 208, label, 18, INK, True)
    start = 345
    for v in range(0, 26, 5):
        x = start + v * 25
        p.line(x, 269, x, 587, RULE, 1.6 if v else 2.8)
        center(p, x, 258, str(v) + "%", 16, MUTED)
    groups = [
        ("all", "All readout pairs"),
        ("local", "Both readouts close"),
        ("one", "Only one close"),
        ("outside", "Neither close"),
    ]
    for i, (band, label) in enumerate(groups):
        y = 310 + i * 78
        p.text(42, y + 6, label, 20, INK, i == 0)
        for panel, j, color in [("W", -1, TEAL), ("R", 1, BLUE)]:
            r = table[panel, band]
            v = 100 * float(r["fraction"])
            pos = y + j * 13
            p.rect(start, pos - 10, 25 * v, 20, color, 3)
            p.text(start + 25 * v + 9, pos + 6, f"{v:.1f}%", 18, color, True)
    p.rect(42, 611, 1036, 73, BG, 8)
    p.text(
        60,
        640,
        "Close means within 100 bases of either edit. The two panels were selected differently.",
        18,
        INK,
    )
    p.text(
        60,
        665,
        "These are changes in forecast error against the model. Biological accuracy remains unknown.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    for draw in (group, gain):
        svg = draw()
        ElementTree.fromstring(svg)
        path = HERE / (draw.__name__ + ".svg")
        if opt.write:
            path.write_text(svg, encoding="utf-8", newline="")
        elif path.read_text(encoding="utf-8") != svg:
            raise ValueError("Figure differs")
        print(path.name)
