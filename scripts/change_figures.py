"""Render two small GitHub figures directly from the archived histogram map."""

import argparse
import json
import gzip
from collections import defaultdict
from xml.etree import ElementTree as ET

from reporter_figures import ROOT, Plot, INK, MUTED, BG, TEAL, LIGHT, WHITE, BLUE

FOLDER = ROOT / "movement"
CLAY = "#9a471e"
WARM = "#fcf1e8"
SKY = "#eaf0fa"


def panel():
    with gzip.open(FOLDER / "results/mouse.json.gz", "rt") as f:
        return json.load(f)["rows"]


def wire(p, x, y, x2, y2, color, stroke):
    mid = (x + x2) / 2
    p.parts.append(
        f'<path d="M{x},{y} C{mid},{y} {mid},{y2} {x2},{y2}" fill="none" stroke="{color}" stroke-width="{stroke}"/>'
    )


def cluster():
    rows = [
        r for r in panel() if len(r["changes"]) == 1 and r["within"]["grade"] == "both"
    ]
    edits = defaultdict(list)
    for r in rows:
        if r["window"] == "R04":
            h = r["within"]
            edits[h["right"], h["left"]].append(r["edit"].split("-")[1])
    keys = sorted(edits)
    position = defaultdict(list)
    pairs = {}
    xy = []
    title = "Eleven edits share just two right-hand positions"
    p = Plot(
        title,
        "In R04, eleven predicted edits select six pairs. All six end at position 1064 or 1088. Eight edits point to 1064. Lines show shared readouts, not transitions.",
        730,
    )
    p.section(42, 40, "R04    /    MOUSE DNA    /    SMFNET PREDICTIONS")
    p.text(42, 85, title, 32, INK, True)
    p.text(
        42,
        120,
        f"One region accounts for 11 of the {len(rows)} single edits that needed both versions’ pairs in two checks.",
        19,
        MUTED,
    )
    for x, title in (
        (155, "11 single edits"),
        (535, "6 selected pairs"),
        (951, "2 right positions"),
    ):
        p.text(x, 174, title, 20, INK, True, "middle")
    p.line(42, 190, 1078, 190)
    for k in keys:
        values = edits[k]
        heights = []
        for item in sorted(values):
            y = 226 + 40 * len(xy)
            heights.append(y)
            xy.append((k, item, y))
        pairs[k] = sum(heights) / len(heights)
        position[k[0]].extend(heights)
    if (len(rows), len(xy), len(keys), len(position)) != (19, 11, 6, 2):
        raise ValueError("Change in grouping")
    for (right, left), y in pairs.items():
        color = TEAL if right == 1064 else BLUE
        ys = position[right]
        wire(p, 648, y, 852, sum(ys) / len(ys), color, 2 + len(edits[right, left]))
    for k, item, y in xy:
        color, fill = (TEAL, LIGHT) if k[0] == 1064 else (BLUE, SKY)
        selected = len(edits[k]) == 5
        wire(p, 246, y, 422, pairs[k], color, 2.4 if selected else 1.7)
        p.rect(64, y - 16, 182, 32, fill, 6)
        p.text(155, y + 6, item, 17, color, True, "middle")
    for (right, left), y in pairs.items():
        color = TEAL if right == 1064 else BLUE
        p.rect(422, y - 16, 226, 32, color, 6)
        p.text(535, y + 6, f"{left}   /   {right}", 17, WHITE, True, "middle")
    for right, ys in position.items():
        y = sum(ys) / len(ys)
        color, fill = (TEAL, LIGHT) if right == 1064 else (BLUE, SKY)
        p.rect(852, y - 44, 198, 88, fill, 14)
        p.text(951, y - 3, str(right), 29, color, True, "middle")
        p.text(951, y + 24, str(len(ys)) + " edits", 17, color, True, "middle")
    p.line(42, 657, 1078, 657)
    p.text(
        42,
        687,
        "Each link shows which positions were used to score an edit. Several edits share the same original counts.",
        17,
        INK,
    )
    p.text(
        42,
        712,
        "No matching edited mouse DNA was measured. The lines do not establish a physical interaction.",
        17,
        MUTED,
    )
    return p.save()


def groups():
    r = next(z for z in panel() if z["edit"] == "W50-C1093A")["within"]
    x, y = r["blocks"][1]
    title = "The answer changes with the group you count"
    p = Plot(
        title,
        "Model predictions for W50-C1093A. Of all 64 predictions, 23 original and 19 edited have right protection. Among those protected on the left, right protection rises from 18 of 28 to 11 of 14.",
        710,
    )
    p.section(42, 40, "W50-C1093A    /    PREDICTIONS    /    FIRST CHECK")
    p.text(42, 84, title, 32, INK, True)
    p.text(
        42,
        120,
        f"Each square represents one predicted molecule. A teal square means protection at {r['right']}.",
        19,
        MUTED,
    )
    for b, (label, g) in enumerate(
        [("All predictions", False), (f"Only those protected at {r['left']}", True)]
    ):
        base = 152 + 226 * b
        p.rect(42, base, 1036, 209, BG, 12)
        p.text(67, base + 36, label, 23, INK, True)

        def fraction(z):
            return (z[3], z[2] + z[3]) if g else (z[1] + z[3], sum(z))

        values = []
        for j, h in enumerate([x, y]):
            a, n = fraction(h)
            v = a / n
            values.append(v)
            yy = base + 65 + 70 * j
            p.text(67, yy + 25, ("Original", "Edited")[j], 18, INK, True)
            for t in range(n):
                p.rect(
                    178 + (t % 32) * 16,
                    yy + (t // 32) * 20,
                    13,
                    16,
                    TEAL if t < a else "#cad8df",
                    2,
                )
            p.text(721, yy + 26, f"{a} / {n}", 19, INK, True)
            p.text(821, yy + 26, f"{v * 100:.1f}%", 19, MUTED)
        change = 100 * (values[1] - values[0])
        p.line(919, base + 56, 919, base + 180)
        p.text(
            998,
            base + 118,
            f"{change:+.2f}",
            30,
            TEAL if change > 0 else CLAY,
            True,
            "middle",
        )
        p.text(998, base + 145, "points", 17, MUTED, False, "middle")
    p.text(
        42,
        639,
        "Protection at both sites falls from 18 to 11. The left group halves from 28 to 14.",
        19,
        INK,
        True,
    )
    p.text(
        42,
        679,
        "Squares are sorted for display. The rows show separate samples. We cannot follow individual molecules.",
        16,
        MUTED,
    )
    return p.save()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    write = ap.parse_args().write
    for k, fn in (("shared", cluster), ("counts", groups)):
        p = FOLDER / (k + ".svg")
        s = fn()
        ET.fromstring(s)
        if write:
            p.write_text(s, encoding="utf-8")
        elif p.read_text(encoding="utf-8") != s:
            raise ValueError(f"{p.name} changed")
        print(p.name, "verified from the count archive")


if __name__ == "__main__":
    main()
