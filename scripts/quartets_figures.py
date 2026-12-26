"""A verified four-row witness for the limits of a pair map."""

import argparse
import sys
from xml.etree import ElementTree
from reporter_figures import Plot, ROOT, INK, TEAL, BLUE, MUTED, WHITE, RED, BG, RULE

sys.path.insert(0, str(ROOT))
from quartets.terminal import confirm, key, read  # noqa: E402

GOLD = "#805108"
PALE = "#FFF0C7"
SOFT = "#E0F3F0"


def draw():
    row = next(r for r in read("matrices") if key(r) == "W22-G850C")
    d = confirm(row)
    if not d["balanced"]:
        raise ValueError("Need a switch with the same protected count on each row")
    p = Plot(
        "All 528 pairs agree. One group changes direction.",
        "SMFNet example for W22-G850C. Four of 128 draws can be rearranged while every pair and every row total stay identical. Within the group protected at 513 and 827, the count protected at 1228 can be 51 or 52 of 56. The original rate was 53 of 58.",
        738,
    )
    p.section(
        44,
        44,
        "MOUSE   /   W22-G850C     •     SAVED PREDICTIONS AND A MATHEMATICAL ALTERNATIVE",
    )
    p.text(44, 94, "Same 528 pairs, different three-site pattern", 35, INK, True)
    p.text(
        44,
        129,
        "Among molecules protected at 513 and 827, how many are also protected at 1228?",
        21,
        MUTED,
    )
    p.dot(55, 164, 8, INK, INK)
    p.text(73, 170, "Protected", 17)
    p.dot(192, 164, 8, WHITE, INK)
    p.text(210, 170, "Accessible", 17)
    p.text(
        389,
        170,
        "Only four draws differ. The other 124 stay exactly the same.",
        18,
        TEAL,
        True,
    )
    for x, part, title, color in (
        (44, "before", "Saved edited draws", TEAL),
        (568, "after", "Another possible table", BLUE),
    ):
        p.rect(x, 193, 507, 270, BG, 11)
        p.text(x + 21, 229, title, 23, color, True)
        p.text(x + 467, 265, "Total", 15, MUTED, True, "middle")
        for j, label in enumerate(d["labels"]):
            h = x + 73 + j * 63
            pin = label in (d["x"], d["y"], d["z"])
            if pin:
                p.rect(h - 29, 243, 58, 202, PALE if label == d["z"] else SOFT, 5)
            p.text(
                h,
                265,
                label,
                16,
                GOLD if label == d["z"] else TEAL if pin else MUTED,
                pin,
                "middle",
            )
        for k, (values, total) in enumerate(d[part]):
            y = 296 + k * 44
            selected = all(values[d["labels"].index(d[t])] == "1" for t in ("x", "y"))
            if selected:
                p.rect(x + 8, y - 19, 491, 38, "#B1E2DA", 5)
            p.text(x + 25, y + 5, "ABCD"[k], 16, INK, True, "middle")
            p.line(x + 51, y, x + 413, y, "#829CA9", 2)
            for j, v in enumerate(values):
                h = x + 73 + j * 63
                c = GOLD if d["labels"][j] == d["z"] else INK
                p.dot(h, y, 10, c if v == "1" else WHITE, c)
            p.text(x + 467, y + 6, total, 18, INK, True, "middle")
    p.text(
        44,
        496,
        "Each green row has both marks. At 1228, B is accessible on the left and D is protected on the right.",
        18,
        INK,
    )
    p.text(
        44,
        524,
        "Totals use all 33 retained sites. Only the six needed to see this rearrangement are drawn.",
        17,
        MUTED,
    )
    p.line(44, 546, 1075, 546, RULE, 2)
    for x, title, h, c in zip(
        (44, 397, 752),
        ("Original DNA", "Saved edited draws", "Same edited pairs"),
        d["counts"],
        (INK, TEAL, BLUE),
        strict=True,
    ):
        a, b = h[-2:]
        p.text(x, 581, title, 19, c, True)
        p.text(x, 625, f"{b} / {a + b}    {b / (a + b):.1%}", 31, c, True)
    p.rect(44, 656, 1031, 58, BG, 8)
    p.text(
        63,
        692,
        "One count flips a tiny decrease into an increase. This is a limit of the summary.",
        21,
        RED,
        True,
    )
    return p.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    path = ROOT / "quartets" / "switch.svg"
    text = draw()
    ElementTree.fromstring(text)
    if parser.parse_args().write:
        path.write_text(text, encoding="utf-8", newline="")
    elif path.read_text(encoding="utf-8") != text:
        raise ValueError("Four-row illustration differs from the source")
    print("Verified the full W22 pair tables, the group rates and the illustration.")


if __name__ == "__main__":
    main()
