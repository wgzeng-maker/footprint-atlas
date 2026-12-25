"""Draw the measured example and the complete gallery of selected edit links from measured marks and stored predictions."""

import argparse
import csv
import gzip
from itertools import combinations
import sys
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "reliability"
sys.path.insert(0, str(STUDY))
sys.path.insert(0, str(ROOT / "visibility"))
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


def sequence_from_cache(region, start, end):
    with gzip.open(ROOT / "visibility/inputs/contexts.csv.gz", "rt") as f:
        (s,) = (r["context"] for r in csv.DictReader(f) if r["region"] == region)
    return s[start - 510 : end - 510]


def letters(fig, x, y, seq, focus, changed, step=52):
    for k, base in enumerate(seq):
        left = x + step * k
        bg = "#d4eee9" if k in focus else ("#ffebce" if k == changed else "#ffffff")
        color = TEAL if k in focus else (OCHRE if k == changed else INK)
        fig.rect(left, y, step - 6, 47, bg, 7, PALE)
        fig.text(left + (step - 6) / 2, y + 32, base, 26, color, 700, "middle")


def selection():
    """Show every substitution in one original motif interval, including exclusions."""
    with (ROOT / "visibility/results/design.csv").open(encoding="utf-8") as f:
        cells = {
            (int(r["version"][1:-1]), r["version"][-1]): r
            for r in csv.DictReader(f)
            if r["window"] == "R00" and 719 <= int(r["version"][1:-1]) <= 730
        }
    sequence = sequence_from_cache("chr16:42769484-42771598", 719, 731)
    if len(cells) != 36 or sequence[1:3] != "GC":
        raise ValueError("R00 design changed")
    count = sum(int(r["included"]) for r in cells.values())
    fig = Figure(
        546,
        "Which edits reached SMFNet?",
        "R00 positions 719 to 730. All edits to 720 or 721 remove the same target. "
        "The grid shows which edits leave all target coordinates intact.",
    )
    fig.text(36, 44, "Which edits reached SMFNet?", 30, INK, 700)
    fig.text(
        36,
        79,
        f"R00   /   One motif interval   /   {count} of {len(cells)} single changes kept the same readable positions.",
        20,
        MUTED,
    )
    fig.line(36, 100, 1084)
    fig.text(36, 136, "Position", 18, MUTED, 700)
    fig.text(36, 177, "Original", 20, INK, 700)
    for j, alt in enumerate("ACGT"):
        fig.text(36, 235 + 51 * j, f"Change to {alt}", 19, INK, 700)
    for i, base in enumerate(sequence):
        p, x = i + 719, 205 + 76 * i
        highlight = p in (720, 721)
        if highlight:
            fig.rect(x - 35, 111, 70, 78, "#ffebce", 8)
        fig.text(x, 136, p, 18, OCHRE if highlight else MUTED, 700, "middle")
        fig.text(x, 178, base, 27, INK, 700, "middle")
        for j, alt in enumerate("ACGT"):
            y = 207 + 51 * j
            if alt == base:
                fig.text(x, y + 28, "·", 31, MUTED, 700, "middle")
                continue
            r = cells[p, alt]
            if r["version"][0] != base:
                raise ValueError("Inconsistent reference")
            if r["included"] == "1":
                label, bg, fg = "Yes", "#d4eee9", TEAL
            elif r["lost"]:
                label, bg, fg = ("Both" if r["gained"] else "Loss"), "#ffebce", OCHRE
            else:
                label, bg, fg = "Gain", "#e4ebf4", INK
            fig.rect(x - 35, y, 70, 41, bg, 6)
            fig.text(x, y + 27, label, 18, fg, 700, "middle")
    fig.line(36, 421, 1084)
    fig.text(
        36,
        454,
        "Yes = simulated.   Gain, Loss or Both = excluded because the readable sites changed.   · = original.",
        19,
        MUTED,
    )
    fig.text(
        36,
        500,
        "All six replacements at 720 or 721 remove the same target at 721.",
        22,
        INK,
        700,
    )
    fig.text(
        36,
        530,
        "This is a selection rule. An excluded edit could still affect the biology.",
        19,
        MUTED,
    )
    return fig.render()


def pilot():
    with (ROOT / "visibility/results/pilot.csv").open(encoding="utf-8") as f:
        results = {r["against"]: r for r in csv.DictReader(f)}
    fig = Figure(
        478,
        "Did a joint prediction help?",
        "The 95% region bootstrap intervals cross zero for all three controls. "
        "The difference is particularly small when controls match all four site frequencies.",
    )
    fig.text(36, 43, "Did a joint prediction help?", 30, INK, 700)
    fig.text(
        36,
        79,
        "Four positions on natural B6 and CAST fragments   /   66 regions   /   Two libraries",
        20,
        MUTED,
    )
    fig.line(36, 103, 1084)
    x0, scale = 560, 72000
    fig.text(36, 143, "Comparison", 19, INK, 700)
    fig.text(345, 143, "Control better", 18, OCHRE, 700)
    fig.text(1064, 143, "Joint prediction better", 18, TEAL, 700, "end")
    fig.rect(36, 288, 1048, 57, "#e5f1f0", 8)
    for ticks in [-3, 0, 3, 6]:
        x = x0 + ticks * 72
        stroke = MUTED if not ticks else PALE
        fig.svg.append(f'<path d="M{x} 162 V355" stroke="{stroke}" stroke-width="2"/>')
        fig.text(
            x, 380, f"{ticks / 1000:+.3f}" if ticks else "0", 17, MUTED, 700, "middle"
        )
    labels = [
        ("chance", "Random assignment"),
        ("independent", "Independent sites"),
        ("match_site_means", "Update frequencies only"),
    ]
    for i, (key, label) in enumerate(labels):
        r, y = results[key], 190 + 63 * i
        lo, mid, hi = [
            round(x0 + float(r[k]) * scale, 2) for k in ("lower", "gain", "upper")
        ]
        if not 330 <= lo <= mid <= hi <= 1084:
            raise ValueError("Pilot scores outside plot")
        fig.text(49, y + 7, label, 20, INK, 700 if i == 2 else 400)
        fig.line(lo, y, hi, color=INK, weight=4)
        fig.dot(mid, y, True)
    fig.text(
        36,
        416,
        "Dots show the gain in average log score per pair (nats). Lines show 95% region bootstrap intervals.",
        19,
        MUTED,
    )
    fig.text(
        36,
        454,
        "All three intervals cross zero. The data leave the advantage uncertain.",
        21,
        INK,
        700,
    )
    return fig.render()


def two_readings():
    region = "chr8:92488000-92490114"
    seq = sequence_from_cache(region, 795, 800)
    with gzip.open(ROOT / "visibility/results/ont_events.csv.gz", "rt") as f:
        events = [
            r
            for r in csv.DictReader(f)
            if r["region"] == region
            and r["edit_position"] == "797"
            and r["separator"] == "796|798"
        ]
    if len(events) != 12 or seq != "TCGCT":
        raise ValueError("Double-mark example changed")
    fig = Figure(
        407,
        "Two marks can depend on one letter",
        "T C G C T on an unchanged mouse sequence. Both C positions depend on the middle G. "
        "If G were replaced with A, neither C would be measurable by this rule.",
    )
    fig.text(36, 49, "Two accessible marks can depend on one letter", 31, INK, 700)
    fig.text(
        36,
        85,
        f"Measured mouse DNA   /   {region}   /   read {events[0]['read']}",
        19,
        MUTED,
    )
    fig.line(36, 109, WIDTH - 36)
    for x, head, dna, caption in [
        (42, "Measured sequence", seq, "Both Cs have a G next to them."),
        (
            591,
            "Hypothetical change",
            seq[:2] + "A" + seq[3:],
            "Neither C has a G next to it.",
        ),
    ]:
        fig.text(x, 153, head, 23, INK, 700)
        for h in range(5):
            fig.text(
                x + 34 + 74 * h,
                190,
                795 + h,
                18,
                OCHRE if h == 2 else MUTED,
                600,
                "middle",
            )
        letters(fig, x, 203, dna, (1, 3), 2, 74)
        fig.text(x, 288, caption, 21, INK)
    fig.line(36, 317, WIDTH - 36)
    fig.text(
        36,
        353,
        "If we kept only shared positions, both measured marks would disappear from the comparison.",
        19,
        INK,
        600,
    )
    fig.text(
        36,
        384,
        "This test only changes the list of positions. We have no measured response to this edit.",
        18,
        MUTED,
    )
    return fig.render()


def fragment_filters():
    from records_io import load, restrict

    dual = load(rule="dual")
    fig = Figure(
        698,
        "Two measured fragments viewed with different filters",
        "Fragment 1815 has two shared accessible calls when both types of target are used. "
        "Fragment 2445 has a single accessible call on its own version that both filters drop.",
    )
    fig.text(36, 48, "What does the filter leave visible?", 31, INK, 700)
    fig.text(
        36,
        87,
        "Each panel shows one measured mouse fragment. Only the list of positions changes.",
        20,
        MUTED,
    )
    fig.dot(52, 125, True)
    fig.text(72, 132, "Protected", 18, INK)
    fig.dot(229, 125, False)
    fig.text(249, 132, "Accessible", 18, INK)
    fig.text(431, 132, "–   Filtered out", 18, INK)
    fig.text(640, 132, "×   No target on this DNA version", 18, INK)
    for row, (fid, left, right, title, caption) in enumerate(
        [
            (
                1815,
                -30,
                10,
                "Using both enzyme targets restores two accessible marks",
                "The extra readings show an interruption.",
            ),
            (
                2445,
                -18,
                26,
                "Even with both targets, the shared list loses the only accessible mark",
                "The C at +1 can be read on CAST only.",
            ),
        ]
    ):
        top = 157 + 247 * row
        fig.line(36, top, WIDTH - 36)
        w, f = next((w, f) for w in dual for f in w.fragments if f.id == fid)
        keep = {s.pos for s in restrict([w], "gch")[0].sites if s.shared}
        cells = [(s, c) for s, c in zip(w.sites, f.calls) if left <= s.pos <= right]
        fig.text(36, top + 36, title, 23, INK, 700)
        fig.text(
            36,
            top + 69,
            f"Fragment {fid}   /   {('B6', 'CAST')[f.version]}",
            17,
            MUTED,
            700,
        )
        fig.text(805, top + 69, "Accessible marks kept", 17, MUTED, 700)
        for t, (s, _) in enumerate(cells):
            fig.text(250 + 59 * t, top + 69, f"{s.pos:+d}", 17, MUTED, 600, "middle")
        for k, label in enumerate(["As recorded", "Shared GCH only", "Both, shared"]):
            y = top + 102 + 40 * k
            fig.text(36, y + 7, label, 19, INK, 600)
            n = 0
            for t, (s, c) in enumerate(cells):
                x = 250 + 59 * t
                included = (True, s.pos in keep, s.both)[k]
                if not included:
                    fig.text(x, y + 7, "–", 23, MUTED, 500, "middle")
                elif c == ".":
                    fig.text(x, y + 7, "×", 21, MUTED, 500, "middle")
                elif c in ("P", "o"):
                    if c == "o":
                        n += 1
                        fig.rect(x - 16, y - 16, 32, 32, "#ffebce", 8)
                    fig.dot(x, y, c == "P")
                else:
                    raise ValueError("Unexpected call")
            fig.text(805, y + 7, n, 21, TEAL if n else OCHRE, 700)
        fig.text(36, top + 226, caption, 18, INK)
    fig.line(36, 648, WIDTH - 36)
    fig.text(
        36,
        679,
        "Positions are offsets from a strain marker. The shorter list keeps only identical GCH triplets.",
        18,
        MUTED,
    )
    return fig.render()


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
        576,
        "The same molecule with three treatments of position 755",
        "Recorded as accessible, position 755 separates two long stretches. "
        "Omitting the position joins them. Keeping the position as unknown permits either answer.",
    )
    fig.text(36, 43, "What if we hide one measured mark?", 30, INK, 700)
    fig.text(36, 77, f"Mouse DNA   /   {region}   /   read {case['row']}", 18, MUTED)
    fig.dot(788, 42, True)
    fig.text(808, 49, "Protected", 19, INK)
    fig.dot(940, 42, False)
    fig.text(960, 49, "Accessible", 19, INK)
    fig.line(36, 102, WIDTH - 36)
    seq = sequence_from_cache(region, 754, 757)
    if seq != "GCT":
        raise ValueError("Unexpected reference")
    fig.text(36, 143, "Measured sequence", 17, MUTED, 700)
    letters(fig, 36, 153, seq, (1,), 0)
    fig.text(258, 143, "Hypothetical change", 17, MUTED, 700)
    letters(fig, 258, 153, "A" + seq[1:], (1,), 0)
    fig.text(509, 154, "If G at 754 became A, the C at 755 would stay.", 21, INK, 700)
    fig.text(509, 187, "The enzyme would lose its target at 755.", 20, INK)
    fig.svg.append('<g transform="translate(0 111)">')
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
        ("Delete site", "One stretch"),
        ("Hide value", "Either is possible"),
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
        "Only the top row was measured. Both tests use copies of this read. Spacing is schematic.",
        18,
        MUTED,
    )
    fig.svg.append("</g>")
    return fig.render()


def network(window, rows, warning):
    height = 301 + 85 * (len(rows) - 1) + (58 if warning else 0)
    fig = Figure(
        height,
        f"Selected SMFNet predictions at {window}",
        "A sequence change connects to a pair of sites and a position sensitive to missing calls. "
        "These selected predictions have no experimental validation."
        + (" " + warning if warning else ""),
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
    if warning:
        fig.rect(36, height - 118, WIDTH - 72, 42, "#ffebce", 7)
        fig.text(50, height - 90, warning, 18, OCHRE, 700)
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

    with (ROOT / "visibility/results/selected.csv").open() as f:
        audits = {(r["window"], r["version"], r["mode"]): r for r in csv.DictReader(f)}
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
        "**The sequence check asks a separate question.** Which predictions would lose their direction if readings near the edit were uncertain on both versions? "
        "The first check uses retained sites where the available labeling routes change, for example from both CpG and GpC to CpG alone. The wider check uses all sites within five bases of an edit. "
        "The diagram flags either loss of direction. The dashed line still shows a site chosen by the earlier sensitivity analysis. "
        "[What these warnings mean](../visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem) · [Why R06 has two different site numbers](walkthrough.md#why-r06-has-two-different-site-numbers)",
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
        alerts = []
        for r in rows:
            for mode in ("eligibility", "eleven"):
                a = audits[window, r["version"], mode]
                if a["within_sign"] == "unresolved":
                    alerts.append(a)
                    break
        warning = ""
        if alerts:
            if len(alerts) == 1:
                row = alerts[0]
                marks = row["withheld"].replace("|", ", ")
                what = (
                    "Labeling context"
                    if row["mode"] == "eligibility"
                    else "Wider check"
                )
                warning = f"{what}   /   {row['version']} could go either way if calls at {marks} are unknown."
            else:
                marks = sorted(
                    set(x for a in alerts for x in a["withheld"].split("|")), key=int
                )
                warning = f"Wider check   /   {len(alerts)} directions become uncertain if calls at {', '.join(marks)} are unknown."
        yield path, network(window, rows, warning)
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
        for r in rows:
            narrow, wide = [
                audits[window, r["version"], m] for m in ("eligibility", "eleven")
            ]
            if not narrow["withheld"] and wide["within_sign"] != "unresolved":
                continue
            a = narrow if narrow["withheld"] else wide
            label = "Labeling context" if a is narrow else "Wider check"
            sites = a["withheld"].replace("|", ", ")
            result = "The direction holds."
            if a["within_sign"] == "unresolved":
                lo, hi = [float(a["within_" + b]) * 100 for b in ("min", "max")]
                result = f"The change can range from {lo:+.1f} to {hi:+.1f} percentage points."
            doc.append(
                f"* **{label}** for `{r['version']}` assumes unknown readings at {sites} on both sequences. {result}"
            )
            doc.append("")
    doc += [
        "[Selected results](../reliability/results/edit_links.csv) · [All pair summaries](../reliability/exports/summary.csv) · [Missing readings](../reliability/SITE_LOSS.md)",
        "",
    ]
    yield "networks.md", "\n".join(doc)


def pair_example():
    """Show only the four rows that differ between measured and alternate tables."""
    sys.path.insert(0, str(ROOT / "replication"))
    from verify_patterns import example

    pos, words = example()
    fig = Figure(
        632,
        "Same six pair tables, different molecules",
        "Mouse region 22. Four of ten measured fragments can be rearranged without changing "
        "any pair counts or the total protected sites on each fragment.",
    )
    fig.text(36, 44, "Can a network of pairs tell us the full pattern?", 30, INK, 700)
    fig.text(
        36,
        81,
        "Mouse region 22   /   B6, library CI   /   Four rows differ. The other six match and are set aside.",
        20,
        MUTED,
    )
    fig.dot(51, 121, True)
    fig.text(72, 128, "Protected call", 19)
    fig.dot(247, 121, False)
    fig.text(268, 128, "Accessible call", 19)
    fig.text(
        1082,
        128,
        "A to D are four measured positions, in DNA order.",
        18,
        MUTED,
        400,
        "end",
    )
    for j, (title, ids) in enumerate(
        zip(["Measured molecules", "One possible rearrangement"], words, strict=True)
    ):
        x = 36 + 536 * j
        fig.rect(x, 153, 512, 316, "#ffffff", 12, PALE)
        fig.text(x + 23, 189, title, 22, TEAL if not j else OCHRE, 700)
        fig.line(x + 23, 205, x + 489)
        for i in range(4):
            fig.text(x + 130 + 86 * i, 235, chr(65 + i), 20, INK, 700, "middle")
            fig.text(x + 130 + 86 * i, 257, f"{pos[i]:+d}", 16, MUTED, 400, "middle")
        fig.text(x + 464, 251, "Total", 17, MUTED, 600, "middle")
        for i, code in enumerate(ids):
            y = 286 + 48 * i
            binary = f"{code:04b}"
            fig.text(x + 21, y + 6, f"Row {i + 1}", 17, MUTED)
            fig.line(x + 104, y, x + 414, PALE, 4)
            for m, b in enumerate(binary):
                fig.dot(x + 130 + 86 * m, y, b == "1")
            fig.text(x + 464, y + 6, binary.count("1"), 20, INK, 700, "middle")
    fig.text(36, 509, "Both protected in these four rows", 20, INK, 700)
    for m, (i, j) in enumerate(combinations(range(4), 2)):
        counts = [
            sum(f"{w:04b}"[i] == f"{w:04b}"[j] == "1" for w in group) for group in words
        ]
        if counts[0] != counts[1]:
            raise ValueError("Example pair changed")
        x = 431 + 111 * m
        fig.rect(x, 484, 97, 36, "#dcf0eb", 6)
        fig.text(
            x + 48,
            509,
            f"{chr(65 + i)}{chr(65 + j)}   {counts[0]}",
            19,
            TEAL,
            700,
            "middle",
        )
    fig.line(36, 544, 1084)
    fig.text(
        36,
        579,
        "Every pair gives the same counts on both sides. Each row keeps its total.",
        22,
        INK,
        700,
    )
    fig.text(
        36,
        609,
        "Only the left side was observed. Look at row 1 to see what changes when we keep the whole molecule.",
        19,
        MUTED,
    )
    return fig.render()


def masked_read():
    """A deliberately small, artificial example of the held-block task."""
    fig = Figure(
        660,
        "Where do the hidden marks belong?",
        "Two molecules from the same version of DNA. In the four hidden columns, "
        "each molecule has two protected calls and each column has one. "
        "There are six possible assignments.",
    )
    fig.text(36, 44, "Where do the hidden marks belong?", 30, INK, 700)
    fig.text(
        36,
        83,
        "Illustration   /   Two different molecules from the same DNA version",
        20,
        MUTED,
    )
    fig.dot(777, 76, True)
    fig.text(798, 83, "Protected", 18)
    fig.dot(928, 76, False)
    fig.text(949, 83, "Accessible", 18)
    fig.line(36, 108, 1084)
    fig.rect(372, 129, 338, 169, "#ffefd8", 11)
    fig.text(541, 159, "Calls hidden from SMFNet", 19, OCHRE, 700, "middle")
    for num, pattern in enumerate(["011????000", "000????011"]):
        y = 200 + 61 * num
        fig.text(40, y + 7, "Read " + str(num + 1), 21, INK, 700)
        fig.line(150, y, 951, PALE, 4)
        for i, b in enumerate(pattern):
            x = 177 + i * 81
            if b == "?":
                fig.rect(x - 15, y - 18, 30, 36, "#ffffff", 6, "#dfb47f")
                fig.text(x, y + 8, "?", 23, OCHRE, 700, "middle")
            else:
                fig.dot(x, y, b == "1")
    fig.text(
        36, 337, "We score six possible arrangements of the hidden calls.", 23, INK, 700
    )
    fig.text(
        36,
        368,
        "Each read keeps two protected calls in the gap. Each position keeps one.",
        20,
        MUTED,
    )
    for m, choice in enumerate(combinations(range(4), 2)):
        start = 37 + 177 * m
        fig.rect(start, 393, 159, 128, "#ffffff", 10, TEAL if not m else PALE)
        for row, y in enumerate((428, 475)):
            fig.line(start + 19, y, start + 141, PALE, 3)
            for col in range(4):
                fig.dot(start + 26 + col * 36, y, (col in choice) != (row == 1))
    fig.text(117, 550, "Example truth", 17, TEAL, 700, "middle")
    fig.text(
        656,
        550,
        "Five other arrangements with exactly the same totals",
        18,
        MUTED,
        400,
        "middle",
    )
    fig.line(36, 571, 1084)
    fig.text(
        36,
        606,
        "Score how much probability each forecast gives the measured arrangement.",
        22,
        INK,
        700,
    )
    fig.text(
        36,
        637,
        "Repeat with the two DNA versions sharing a forecast. Does matching the DNA improve the score?",
        19,
        MUTED,
    )
    return fig.render()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Verify generated files without writing"
    )
    args = parser.parse_args()
    files = {
        "masked-read.svg": masked_read(),
        "same-pairs.svg": pair_example(),
        "one-reading.svg": molecule(),
        "selection.svg": selection(),
        "pilot.svg": pilot(),
        "two-readings.svg": two_readings(),
        "fragment-filters.svg": fragment_filters(),
        **dict(gallery()),
    }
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
