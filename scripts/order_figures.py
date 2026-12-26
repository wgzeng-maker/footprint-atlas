"""Redraw three explanatory figures from the published comparison tables."""

import argparse
from statistics import mean
from xml.etree import ElementTree

from reporter_figures import (
    Plot,
    ROOT,
    INK,
    MUTED,
    TEAL,
    LIGHT,
    BLUE,
    RED,
    BG,
    WHITE,
    read,
)


def single(name, **where):
    (r,) = [
        r
        for r in read(name, "ordering")
        if all(r[k] == str(v) for k, v in where.items())
    ]
    return r


def collapse(values):
    x = list(map(int, values.split("|")))
    return tuple(a + b for a, b in zip(x[:4], x[4:], strict=True))


def example():
    edit = "R01-G922C"
    r = single("nearby", edit=edit, left=882, right=956)
    obs = single("observed", edit=edit, label="more", source="reserve")
    title = "How often is position 956 protected?"
    p = Plot(
        title,
        "Original and edited SMFNet predictions, grouped by the call at 882. The difference falls from 38 points to one. Measured calls are available only on the original.",
        631,
    )
    p.section(
        40, 39, "MOUSE     /     R01-G922C     /     ADDITIONAL MODEL PREDICTIONS"
    )
    p.text(40, 85, title, 34, INK, True)
    p.text(
        40,
        122,
        "Group the molecules by what happens at a second position on the same DNA.",
        21,
        MUTED,
    )
    p.rect(40, 153, 1040, 88, BG, 10)
    x0 = 160

    def pos(i):
        return x0 + (i - 882) * 800 / 74

    for y in (198, 207):
        p.line(85, y, 1035, y, INK, 2)
    for i in range(876, 963):
        p.line(pos(i), 198, pos(i), 207, MUTED, 1)
    for i, s, c in (
        (882, "Group at 882", BLUE),
        (922, "Change G to C at 922", RED),
        (956, "Read at 956", TEAL),
    ):
        p.dot(pos(i), 202, 10, c, WHITE)
        p.text(pos(i), 181, s, 18, c, True, "middle")
    p.text(560, 233, "Positions within the input sequence", 15, MUTED, False, "middle")
    p.text(40, 286, "Call at 882", 17, MUTED, True)
    for i, (key, label, color) in enumerate(
        (("reference", "Original", BLUE), ("alternative", "Edited", TEAL))
    ):
        x = 293 + i * 409
        aa, ab, ba, bb = collapse(r[key])
        n = aa + ab + ba + bb
        p.text(x, 286, f"{label}   ·   {n} draws", 20, color, True)
        for k, (mark, total) in enumerate(((ab, aa + ab), (bb, ba + bb))):
            y = 320 + 66 * k
            if not i:
                p.dot(52, y + 9, 8, INK if k else WHITE, INK)
                p.text(74, y + 16, "Protected" if k else "Open", 22, INK, True)
            p.rect(x, y, 244, 20, BG, 3)
            p.rect(x, y, 244 * mark / total, 20, color, 3)
            p.text(x + 255, y + 18, f"{mark / total:.1%}", 22, color, True)
            p.text(x, y + 42, f"{mark} of {total} protected at 956", 16, MUTED)
        gap = bb / (ba + bb) - ab / (aa + ab)
        p.text(x, 481, f"{100 * gap:.1f} points", 26, color, True)
    p.line(40, 447, 1080, 447)
    p.text(40, 480, "Difference", 23, INK, True)
    p.rect(40, 509, 1040, 98, LIGHT, 10)
    p.text(
        60,
        542,
        f"Only the original was measured. Both sites were readable on {obs['complete']} of {obs['total']} molecules.",
        20,
        TEAL,
        True,
    )
    p.text(
        60,
        576,
        f"Strongest predicted link change across the wide search. Adjusted p = {float(r['adjusted']):.3f} exceeds 0.05.",
        19,
        INK,
    )
    return p.save()


def selection():
    h = read("families", "ordering")
    trial = [r for r in h if r["direction"] == "more"]
    n = int(trial[0]["edits"])
    title = "Which rules worked on later predictions?"
    p = Plot(
        title,
        "The full search wins on early draws and loses most of its gain on later ones. Allowing pairs flags two more edits than single positions.",
        550,
    )
    p.section(40, 39, f"MOUSE     /     {n} SIMULATED SINGLE-LETTER EDITS")
    p.text(40, 86, title, 34, INK, True)
    p.text(
        40,
        122,
        "Mean increase in the fraction of draws meeting each rule, in percentage points",
        20,
        MUTED,
    )
    p.rect(40, 144, 1040, 55, BG, 8)
    p.text(57, 179, "Choose a rule using", 18, MUTED, True)
    for x, s, c in [(372, "First 64 draws", BLUE), (672, "Next 128 draws", TEAL)]:
        p.rect(x, 165, 12, 12, c, 2)
        p.text(x + 20, 179, s, 18, c, True)
    p.text(1058, 179, "Passed", 18, MUTED, True, "end")
    names = {
        "count": "Total protected count",
        "site": "One position",
        "pair": "Up to two positions",
        "full": "Any increasing rule",
    }
    for i, k in enumerate(("count", "site", "pair", "full")):
        (r,) = [r for r in trial if r["family"] == k]
        y = 238 + i * 62
        if i == 2:
            p.rect(40, y - 36, 1040, 58, LIGHT, 7)
        p.text(57, y, names[k], 20, INK, i == 2)
        for x, key, c in ((372, "discovery", BLUE), (672, "later", TEAL)):
            value = 100 * float(r[key])
            p.rect(x, y - 16, 186, 16, "#E6EBEF", 3)
            p.rect(x, y - 16, 186 * value / 20, 16, c, 2)
            p.text(x + 247, y, f"{value:.1f}", 21, c, True, "end")
        p.text(1058, y, r["passed"], 21, TEAL if i == 2 else INK, True, "end")
    p.line(40, 453, 1080, 453)
    p.text(
        40,
        486,
        "The pair search retained all 17 single-position flags and added two.",
        21,
        INK,
        True,
    )
    p.text(
        40,
        519,
        "Passing required a large enough increase and two corrected checks on later draws.",
        19,
        MUTED,
    )
    return p.save()


def context():
    rows = [
        r
        for r in read("flank_scores", "ordering")
        if r["method"] == "gapped"
        and r["metric"] == "difference"
        and float(r["penalty"]) == 0.1
    ]
    title = "Probe locations change the answer"
    p = Plot(
        title,
        "Error in predicted differences between reporter backgrounds. With the nearest probes, linking inside and outside pairs on the same read buys 0.06 points. Using the same coordinates across backgrounds changes the result.",
        597,
    )
    p.section(
        40, 39, "MEASURED REPORTERS     /     DOUGHTY ET AL.     /     GAPPED MAPPING"
    )
    p.text(40, 85, title, 35, INK, True)
    p.text(
        40,
        121,
        "How closely can four marks reproduce the authors’ TF annotation rates?",
        21,
        MUTED,
    )
    p.text(
        40,
        153,
        "Mean error in the difference between two DNA backgrounds, in points. Smaller is better.",
        19,
        MUTED,
    )
    p.rect(40, 177, 1040, 86, BG, 9)
    for x, w, s, c in [
        (280, 205, "Outside", TEAL),
        (510, 132, "Inside", BLUE),
        (665, 205, "Outside", TEAL),
    ]:
        p.text(x + w / 2, 207, s, 18, c, True, "middle")
    p.line(200, 235, 950, 235, INK, 2)
    p.rect(496, 217, 160, 36, "#E0EAF8", 5)
    p.text(576, 242, "TetO motif", 17, INK, True, "middle")
    for x in (382, 495, 656, 768):
        p.dot(x, 235, 9, BLUE if 490 < x < 660 else TEAL, WHITE)
    p.text(40, 302, "Information retained", 18, MUTED, True)
    names = [
        ("inner", "Two inside marks"),
        ("outer", "Two outside marks"),
        ("product", "Both pairs, re-paired"),
        ("full", "All four on one read"),
    ]
    for i, (layout, name, color) in enumerate(
        (
            ("nearest", "Nearest outside sites", TEAL),
            ("shared", "Shared coordinates", BLUE),
        )
    ):
        x = 392 + i * 363
        p.text(x, 302, name, 19, color, True)
        group = [r for r in rows if r["layout"] == layout]
        if len(group) != 3:
            raise ValueError("Expected three later comparisons")
        for j, (k, label) in enumerate(names):
            y = 345 + j * 49
            if not i:
                p.text(40, y, label, 20, INK, j == 3)
            value = 100 * mean(float(r[k]) for r in group)
            p.rect(x, y - 15, 232, 16, BG, 2)
            p.rect(x, y - 15, 232 * value / 22, 16, color, 2)
            p.text(x + 315, y, f"{value:.2f}", 21, color, True, "end")
    p.line(40, 515, 1080, 515)
    p.text(
        40,
        547,
        "Re-pairing keeps the two pairs’ separate distributions and removes the link between them.",
        19,
        INK,
    )
    p.text(
        40,
        576,
        "The authors also used local marks to infer TF occupancy. This measures agreement with their calls.",
        18,
        MUTED,
    )
    return p.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for draw in (example, selection, context):
        path = ROOT / "ordering" / (draw.__name__ + ".svg")
        data = draw()
        ElementTree.fromstring(data)
        if args.write:
            path.write_text(data, encoding="utf-8", newline="")
        elif data != path.read_text(encoding="utf-8"):
            raise ValueError("Stale figure " + path.name)
    print("Verified three figures for protection rules and reporter measurements.")
