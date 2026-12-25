"""Draw the measured example and the complete gallery of selected edit links from measured marks and stored predictions."""

import argparse
import csv
import gzip
import sys
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "reliability"
sys.path.insert(0, str(STUDY))
from records import read  # noqa: E402

INK = "#102d45"
MUTED = "#445f74"
TEAL = "#00746b"
OCHRE = "#9b470b"
PALE = "#d7e0e6"
WIDTH = 1120


class Figure:
    def __init__(self, height, title, description):
        self.svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" '
            f'viewBox="0 0 {WIDTH} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            '<g font-family="Arial, Helvetica, sans-serif">',
        ]
        self.rect(1, 1, WIDTH - 2, height - 2, "#f7fafc", 16, PALE)

    def rect(self, x, y, w, h, color, radius=0, border="none"):
        self.svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}" '
            f'rx="{radius}" stroke="{border}" stroke-width="1.5"/>'
        )

    def text(self, x, y, value, size=19, color=INK, weight=400, align="start"):
        self.svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
            f'text-anchor="{align}">{escape(str(value))}</text>'
        )

    def line(self, x, y, end, color=PALE, weight=2, dash="none"):
        self.svg.append(
            f'<path d="M{x} {y} H{end}" stroke="{color}" stroke-width="{weight}" '
            f'stroke-dasharray="{dash}" stroke-linecap="round"/>'
        )

    def dot(self, x, y, protected):
        fill = TEAL if protected else "#ffffff"
        stroke = TEAL if protected else INK
        self.svg.append(
            f'<circle cx="{x}" cy="{y}" r="9" stroke="{stroke}" stroke-width="3" fill="{fill}"/>'
        )

    def render(self):
        return "\n".join(self.svg + ["</g>", "</svg>", ""])


def molecule():
    region = "chr17:33513079-33515193"
    with gzip.open(STUDY / "results/active_boundary_cases.csv.gz", "rt") as f:
        (case,) = (
            r for r in csv.DictReader(f) if r["region"] == region and r["site"] == "755"
        )
    window = next(w for w in read(STUDY / "inputs/active.bin.gz") if w.key == region)
    row = window.index.tolist().index(int(case["row"]))
    pos = list(map(int, case["positions"].split("|")))
    sites = window.p.tolist()
    marks = [int(window.x[row, sites.index(p)]) for p in pos]
    middle = pos.index(int(case["site"]))
    if marks != [0] + [1] * (middle - 1) + [0] + [1] * (len(pos) - middle - 2) + [0]:
        raise ValueError("The selected read no longer has the illustrated break.")
    fig = Figure(
        465,
        "The same molecule with three treatments of position 755",
        "Recorded as accessible, position 755 separates two long stretches. "
        "Omitting the position joins them. Keeping the position as unknown permits either answer.",
    )
    fig.text(36, 43, "How one reading changes a footprint", 30, INK, 700)
    fig.text(36, 77, f"Mouse DNA   /   {region}   /   read {case['row']}", 18, MUTED)
    fig.dot(788, 42, True)
    fig.text(808, 49, "Protected", 19, INK)
    fig.dot(940, 42, False)
    fig.text(960, 49, "Accessible", 19, INK)
    fig.line(36, 102, WIDTH - 36)
    xs = [214 + i * 52 for i in range(len(pos))]
    pivot = xs[middle]
    fig.rect(pivot - 24, 115, 48, 274, "#ffebce", 12)
    fig.text(36, 143, "Position", 17, MUTED, 700)
    for x, p in zip(xs, pos, strict=True):
        focus = x == pivot
        fig.text(
            x, 143, p, 17, OCHRE if focus else MUTED, 700 if focus else 400, "middle"
        )
    fig.text(840, 143, "Call at 702 and 808", 17, MUTED, 700)
    labels = [
        ("As recorded", "Two stretches"),
        ("Site omitted", "One stretch"),
        ("Call unknown", "Either is possible"),
    ]
    for i, (setting, result) in enumerate(labels):
        y = 193 + 80 * i
        fig.text(36, y + 7, setting, 21, INK, 700)
        fig.text(840, y + 7, result, 21, OCHRE if i == 2 else INK, 700)
        fig.line(xs[0], y, xs[-1], "#b3c6d1", 3)
        fig.line(xs[1], y, xs[middle - 1], TEAL, 7)
        fig.line(xs[middle + 1], y, xs[-2], TEAL, 7)
        if i == 1:
            fig.line(xs[middle - 1], y, xs[middle + 1], TEAL, 7)
        elif i == 2:
            fig.line(xs[middle - 1], y, xs[middle + 1], OCHRE, 3, "5 6")
            fig.rect(pivot - 13, y - 16, 26, 32, "#ffebce")
            fig.text(pivot, y + 9, "?", 28, OCHRE, 700, "middle")
        for x, mark in zip(xs, marks, strict=True):
            if x != pivot or i == 0:
                fig.dot(x, y, mark)
    fig.line(36, 404, WIDTH - 36)
    fig.text(
        36,
        441,
        "Positions are local. Spacing is schematic. Lines group the calls under the footprint rule.",
        18,
        MUTED,
    )
    return fig.render()


def network(window, rows):
    height = 301 + 85 * (len(rows) - 1)
    fig = Figure(
        height,
        f"Selected SMFNet predictions at {window}",
        "A sequence change connects to a pair of sites and a position sensitive to missing calls. "
        "These selected predictions have no experimental validation.",
    )
    fig.text(36, 46, "Which pairs respond to a simulated edit?", 30, INK, 700)
    fig.text(
        36,
        81,
        f"{window}   /   Change in the joined share among draws with two long labels",
        19,
        MUTED,
    )
    fig.line(36, 105, WIDTH - 36)
    fig.text(36, 142, "Sequence edit", 18, MUTED, 700)
    fig.text(384, 142, "Change in percentage points", 18, MUTED, 700, "middle")
    fig.text(659, 142, "Readout pair", 18, MUTED, 700, "middle")
    fig.text(968, 142, "Sensitive site", 18, MUTED, 700, "middle")
    pairs = {}
    for i, r in enumerate(rows):
        key = r["version"]
        y = 195 + i * 85
        pair = (r["left"], r["right"], r["site"])
        delta = int(r["y"]) / int(r["ny"]) - int(r["x"]) / int(r["nx"])
        color = TEAL if delta > 0 else OCHRE
        pairs.setdefault(pair, []).append((y, color))
        fig.rect(36, y - 25, 202, 50, "#ffffff", 9, PALE)
        fig.text(137, y + 7, key.replace("+", " + "), 21, INK, 700, "middle")
        fig.line(238, y, 323, color, 3)
        fig.text(
            384,
            y + 8,
            f"{delta * 100:+.1f}".replace("-", "−"),
            24,
            color,
            700,
            "middle",
        )
    for (left, right, site), points in pairs.items():
        center = sum(y for y, _ in points) / len(points)
        for y, color in points:
            fig.svg.append(
                f'<path d="M442 {y} C502 {y}, 497 {center}, 559 {center}" '
                f'fill="none" stroke="{color}" stroke-width="3"/>'
            )
        fig.rect(559, center - 26, 200, 52, INK, 9)
        fig.text(659, center + 8, f"{left}  /  {right}", 22, "#ffffff", 700, "middle")
        fig.line(761, center, 903, MUTED, 2, "5 6")
        fig.rect(903, center - 25, 130, 50, "#ffffff", 9, PALE)
        fig.text(968, center + 7, site, 21, INK, 700, "middle")
    fig.line(36, height - 65, WIDTH - 36)
    fig.text(
        36,
        height - 29,
        "Dashed links show where missing calls could change the result. No edited DNA was measured.",
        18,
        MUTED,
    )
    return fig.render()


def gallery():
    """Group only identical (pair, sensitive site) nodes to avoid ambiguous branches."""
    with (STUDY / "results/edit_links.csv").open() as f:
        groups = {}
        for r in csv.DictReader(f):
            k = r["left"], r["right"], r["site"]
            groups.setdefault(r["window"], {}).setdefault(k, []).append(r)
    with (STUDY / "exports/summary.csv").open() as f:
        sizes = {
            (r["window"], r["version"]): (r["wt_rows"], r["alt_rows"])
            for r in csv.DictReader(f)
        }
    with (STUDY / "results/loss_links.csv").open() as f:
        loci = {r["window"]: r["region"] for r in csv.DictReader(f)}

    doc = [
        "# Selected SMFNet edit networks",
        "",
        "[Project](../README.md) · [How to read a link](walkthrough.md) · [Selection and limits](../reliability/EDIT_CHECK.md)",
        "",
        "The earlier screen selected one pair per edit based on the change in the joined share among draws with long protection at both positions. "
        "Each diagram connects that edit to its selected pair and a site where losing readings could change the direction. "
        "The site can lie outside the pair because nearby marks also determine footprint length.",
        "",
        "**Each table gives both denominators.** The first fraction uses all draws. The second uses only draws with long protection at both positions. "
        "The last column gives the smallest number of deliberately hidden calls at the indicated site that allows a tie or reversal. "
        "A smaller number means the direction requires fewer missing calls to challenge. It does not estimate how likely that loss is.",
        "",
        "The 32 comparisons are exploratory. None passed the original multiple-testing correction. "
        "Positions are local to each input. Coordinates identify the measured reference region. No edited DNA was measured.",
        "",
        " · ".join(f"[{window}](#{window.lower()})" for window in groups),
        "",
    ]
    for window, pairs in groups.items():
        rows = [
            row
            for group in pairs.values()
            for row in sorted(group, key=lambda r: int(r["changes"]))
        ]
        path = f"networks/{window}.svg"
        yield path, network(window, rows)
        doc.extend(
            [
                f"## {window}",
                "",
                f"`{loci[window]}` · `python3 reliability/view.py network --window {window}`",
                "",
                f"![Simulated edit links at {window}. Counts are listed below.]({path})",
                "",
                "| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |",
                "| --- | --- | --- | --- | --- |",
            ]
        )
        for r in rows:
            wt, alt = sizes[window, r["version"]]
            doc.append(
                f"| `{r['version']}` | {r['left']} / {r['right']} | "
                f"{r['x']}/{wt} → {r['y']}/{alt} | "
                f"{r['x']}/{r['nx']} → {r['y']}/{r['ny']} | "
                f"{r['minimum']} at {r['site']} |"
            )
        doc.append("")
    doc += [
        "[Selected results](../reliability/results/edit_links.csv) · [All pair summaries](../reliability/exports/summary.csv) · [Missing readings](../reliability/SITE_LOSS.md)",
        "",
    ]
    yield "networks.md", "\n".join(doc)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Verify generated files without writing"
    )
    args = parser.parse_args()
    files = {"one-reading.svg": molecule(), **dict(gallery())}
    for name, content in files.items():
        target = ROOT / "docs" / name
        data = content.encode("utf-8")
        if args.check:
            if target.read_bytes() != data:
                raise SystemExit(f"Stale file {target.name}")
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    print(
        "Verified" if args.check else "Wrote",
        len(files) - 1,
        "figures and the network index.",
    )


if __name__ == "__main__":
    main()
