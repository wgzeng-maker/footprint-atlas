"""A compact, data-derived view of the three held single-site contrasts."""

from pathlib import Path
import csv
import argparse

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "docs/held-sites.svg"


def read(name):
    with (ROOT / "field/results" / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def three():
    ranks = {r["region"]: r for r in read("ranks")}
    chosen = {r["region"]: r for r in read("nominated") if r["question"] == "site"}
    found = [
        t for t in read("local") if t["question"] == "site" and t["passes"] == "True"
    ]
    for r in sorted(found, key=lambda r: float(r["p"])):
        key = r["region"]
        item = chosen[key]

        def label(v):
            cells = [
                list(map(int, item[side + "_" + v].split("|")))
                for side in ("forward", "reverse")
            ]
            return sum(c[1] for c in cells), sum(map(sum, cells))

        yield (
            key,
            label("wt"),
            label("alt"),
            int(ranks[key]["sites"]),
            int(ranks[key]["pairs"]),
        )


def figure():
    cut = read("cuts")[0]
    n, budget = map(int, [cut["regions"], cut["slots"]])
    items = list(three())
    if len(items) != 3:
        raise ValueError("Review the layout for a changed number of hits")
    navy = "#142e42"
    blue = "#335a87"
    sea = "#006a61"
    dim = "#476272"
    amber = "#8d431c"
    out = [
        """<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="438" viewBox="0 0 1000 438" role="img" aria-labelledby="title desc">
<title id="title">Three measured differences in protection in human GM12878 cells</title>
<desc id="desc">Each dot shows the protected fraction among held molecules of one DNA version. Site and pair rankings put 14-11 and 14-08 inside the top 86 regions. They place 7-14 at ranks 154 and 138, outside both lists.</desc>
<rect width="1000" height="438" rx="16" fill="#f5f8f8"/>
<g font-family="system-ui,Arial,sans-serif" style="font-variant-numeric:tabular-nums">"""
    ]

    def text(x, y, t, size=16, color=navy, weight=500, anchor="start"):
        out.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{t}</text>'
        )

    def line(x1, y1, x2, y2, c, w=1):
        out.append(
            f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{c}" stroke-width="{w}" stroke-linecap="round"/>'
        )

    def dot(x, y, c):
        out.append(
            f'<circle cx="{x}" cy="{y}" r="8" fill="{c}" stroke="#fff" stroke-width="2"/>'
        )

    text(30, 35, "HUMAN FIBER-SEQ    /    GM12878", 14, sea, 700)
    text(30, 73, "One local difference fell outside both shortlists", 29, navy, 700)
    text(
        30,
        104,
        "The pilot chose one position per region. The dots show its protection rate in separate molecules.",
        17,
        dim,
    )
    badges = [
        ("Region", 32),
        ("Reference", 457),
        ("Alternative", 570),
        ("Site rank", 699),
        ("Pair rank", 801),
        ("Top " + str(budget), 916),
    ]
    for title, x in badges:
        text(
            x,
            151,
            title,
            15,
            blue if title == "Reference" else sea if title == "Alternative" else dim,
            650,
            "start" if x == 32 else "middle",
        )
    for x, v in [(141, 0), (260, 50), (379, 100)]:
        text(x, 151, f"{v}%", 13, dim, 500, "middle")
    line(30, 163, 970, 163, "#c9d8dd")
    for i, (key, ref, alt, a, b) in enumerate(items):
        y = 199 + i * 65
        missed = min(a, b) > budget
        if missed:
            out.append(
                f'<rect x="18" y="{y - 30}" width="964" height="60" rx="10" fill="#feeddc"/>'
            )
        elif i:
            line(30, y - 33, 970, y - 33, "#dbe4e6")
        text(32, y + 7, key, 20, navy, 700)
        line(141, y, 379, y, "#c2d2d8", 3)
        line(260, y - 6, 260, y + 6, "#a8bdc6", 1.5)
        x1, x2 = [round(141 + 238 * h / total, 3) for h, total in (ref, alt)]
        line(x1, y, x2, y, "#72919e", 4)
        dot(x1, y, blue)
        dot(x2, y, sea)
        for (h, total), x, c in ((ref, 457, blue), (alt, 570, sea)):
            text(x, y + 7, f"{h}/{total}", 19, c, 670, "middle")
        for value, x in ((a, 699), (b, 801)):
            text(
                x,
                y + 7,
                str(value),
                19,
                amber if value > budget else navy,
                650,
                "middle",
            )
        label = "Neither" if missed else "Both" if max(a, b) <= budget else "One"
        text(916, y + 7, label, 17, amber if missed else sea, 700, "middle")
    text(
        30,
        389,
        f"Lower ranks come first. Each shortlist kept {budget} of {n} regions. Counts pool the two read orientations.",
        15,
        dim,
    )
    text(
        30,
        414,
        "Natural DNA variants from one study. Three sites passed correction across 708 local tests.",
        15,
        dim,
    )
    out.append("</g></svg>\n")
    return "\n".join(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    if a.check:
        if PATH.read_text() != figure():
            raise ValueError("Run python3 -S field/figure.py to regenerate the figure")
    else:
        PATH.write_text(figure())
