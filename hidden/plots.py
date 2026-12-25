"""Terminal-friendly examples also shown as reproducible SVG figures on GitHub."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hidden.terminal import counts, rows  # noqa: E402
from scripts.atlas_svg import Figure, INK, MUTED, OCHRE, PALE, TEAL  # noqa: E402

BLUE = "#345985"
TINT = "#e3f1ef"


def pts(value, digits=1):
    return f"{100 * value:+.{digits}f}".replace("-", "−")


def chart(title, key, height, description):
    f = Figure(height, title, description)
    f.text(42, 44, f"MOUSE     /     {key}     /     SMFNET PREDICTIONS", 17, TEAL, 700)
    f.text(42, 96, title, 36, INK, 700)
    return f


def cancellation():
    key = "W13-G913T"
    rec, _, left, right, phases, _, _ = counts(key)
    sites = [
        r for r in rows("positions.csv.gz") if r["edit"] == key and r["retained"] == "1"
    ]
    values = [float(r["delta"]) for r in sites]
    peak = max(range(len(sites)), key=lambda i: abs(values[i]))
    mean = sum(values) / len(values)
    f = chart(
        "A small average hides large changes",
        key,
        735,
        "Sixty site-specific protection changes nearly cancel. The largest is an increase of 58.6 percentage points at position 939. Agreement at positions 926 and 936 rises from 28 to 112 of 128 draws per version.",
    )
    f.text(
        42,
        135,
        "Each bar is the change in predicted protection at one readable position.",
        22,
        MUTED,
    )
    f.rect(40, 164, 1040, 322, "#fff", 12, PALE)
    f.text(68, 204, "Edited minus original, percentage points", 18, MUTED, 600)
    f.text(
        1048,
        204,
        f"Average across {len(sites)} sites    {pts(mean, 2)} points",
        21,
        INK,
        700,
        "end",
    )
    zero = 365
    scale = 191
    width = 945 / len(sites)
    for tick in (0.6, 0.3, 0, -0.3):
        y = round(zero - tick * scale, 2)
        f.line(106, y, 1050, PALE if tick else MUTED, 1.4)
        f.text(94, y + 6, pts(tick, 0) if tick else "0", 16, MUTED, 400, "end")
    for j, value in enumerate(values):
        h = abs(value) * scale
        if h:
            f.rect(
                round(106 + j * width + 2, 2),
                round(zero - max(0, value) * scale, 2),
                round(width - 4, 2),
                round(h, 2),
                TEAL if value > 0 else OCHRE,
                1,
            )
    xp = round(106 + (peak + 0.5) * width, 2)
    f.text(
        xp,
        238,
        f"Site {rec['peak_position']}   {pts(values[peak])}",
        18,
        TEAL,
        700,
        "middle",
    )
    f.text(106, 463, "Positions in DNA order, equally spaced here", 17, MUTED)
    f.text(1050, 463, "128 checking draws per version", 17, MUTED, 400, "end")
    f.text(
        42,
        532,
        f"Positions {left} and {right} agreed more often on the same molecule",
        24,
        INK,
        700,
    )
    f.text(
        42,
        563,
        "Agreement means both calls were accessible or both were protected.",
        19,
        MUTED,
    )
    _, u, v = phases[1]
    for j, (name, x, color) in enumerate((("Original", u, BLUE), ("Edited", v, TEAL))):
        y = 593 + 42 * j
        k = x[0] + x[3]
        f.text(56, y + 18, name, 19, INK, 600)
        f.rect(200, y, 610, 21, "#e2e9ef", 4)
        f.rect(200, y, round(610 * k / sum(x), 2), 21, color, 4)
        f.text(840, y + 18, f"{k} / {sum(x)}     ({k / sum(x):.1%})", 20, color, 700)
    f.text(
        42,
        702,
        "This pair was chosen after comparing all pairs on these draws. The edited sequence has no measured reads.",
        17,
        MUTED,
    )
    return f.render()


def diagram():
    key = "W17-C924G"
    links = [r for r in rows("links.csv", ROOT / "hidden/networks") if r["edit"] == key]
    featured = {
        int(r["position"]): float(r["delta"])
        for r in rows("positions.csv.gz")
        if r["edit"] == key
    }
    x, y = [int(r["left"]) for r in links]
    target = int(links[0]["right"])
    top = int(links[0]["peak"])
    _, _, _, _, phases, real, n = counts(key, (x, y))
    _, u, v = phases[1]
    f = chart(
        "Two links can carry the same information",
        key,
        712,
        "Sites 1068 and 1071 connect to 1115. Each link loses about 11 points of agreement. The two neighboring sites agree on 127 of 128 draws of each version and on all 89 original molecules with both measurements. The largest site change is elsewhere at 858.",
    )
    f.text(
        42,
        137,
        "Boxes show the change at each site. Lines show the change in agreement between two sites.",
        20,
        MUTED,
    )
    f.text(
        42,
        168,
        "All changes are in percentage points on the 128 checking draws per version.",
        18,
        MUTED,
    )
    f.rect(42, 197, 244, 265, "#ffffff", 12, PALE)
    f.text(164, 241, "Largest site change", 19, INK, 700, "middle")
    f.text(164, 297, f"Site {top}", 20, MUTED, 600, "middle")
    f.text(164, 348, pts(featured[top]), 40, OCHRE, 700, "middle")
    f.text(164, 425, "Elsewhere in the window", 16, MUTED, 400, "middle")
    f.rect(305, 197, 773, 265, "#fff", 12, PALE)
    for site, link, yy in zip((x, y), links, (266, 393), strict=True):
        f.svg.append(
            f'<path d="M535 {yy} L865 330" fill="none" stroke="{OCHRE}" stroke-width="3"/>'
        )
        f.rect(341, yy - 40, 195, 80, TINT, 9)
        f.text(438, yy - 7, f"Site {site}", 19, INK, 600, "middle")
        f.text(438, yy + 23, pts(featured[site]), 25, TEAL, 700, "middle")
        f.text(
            698,
            yy + (3 if yy < 330 else 11),
            f"{pts(float(link['check_shift']))} agreement",
            18,
            OCHRE,
            700,
            "middle",
        )
    f.rect(863, 287, 181, 86, TINT, 9)
    f.text(953, 320, f"Site {target}", 19, INK, 600, "middle")
    f.text(953, 352, pts(featured[target]), 25, TEAL, 700, "middle")
    f.text(
        42,
        516,
        f"Only {y - x} bases separate {x} and {y}. How often did their calls match?",
        24,
        INK,
        700,
    )
    for j, (label, z) in enumerate(
        (("Predicted original", u), ("Predicted edit", v), ("Measured original", real))
    ):
        xx = 42 + j * 351
        f.text(xx, 560, label, 18, MUTED, 600)
        f.text(xx, 605, f"{z[0] + z[3]} of {sum(z)}", 31, INK, 700)
    f.line(42, 632, 1078)
    f.text(
        42,
        665,
        f"Both calls were available on {sum(real)} of {n} original molecules. There are no measurements for the edit.",
        18,
        MUTED,
    )
    f.text(
        42,
        692,
        "These two links describe nearly identical calls. Neither establishes a relationship between specific proteins.",
        17,
        MUTED,
    )
    return f.render()


def distribution():
    key = "R01-G922A"
    _, _, a, b, phases, real, n = counts(key)
    _, wt, alt = phases[-1]
    f = chart(
        "How a pair changed on additional draws",
        key,
        735,
        "The fraction with matching calls at positions 882 and 916 increases from 236 to 609 out of 832 additional simulated molecules. The largest loss is the accessible and protected combination. Only the original DNA was measured.",
    )
    f.text(
        42,
        139,
        f"Each row shows the calls at {a} and {b} on the same molecule.",
        21,
        MUTED,
    )
    f.dot(758, 132, False)
    f.text(776, 139, "Accessible", 18, MUTED)
    f.dot(929, 132, True)
    f.text(948, 139, "Protected", 18, MUTED)
    f.rect(40, 169, 1040, 355, "#fff", 12, PALE)
    f.text(97, 213, str(a), 19, MUTED, 700, "middle")
    f.text(176, 213, str(b), 19, MUTED, 700, "middle")
    for offset, label, cells, color in (
        (237, "Original", wt, BLUE),
        (668, "G922A", alt, TEAL),
    ):
        f.text(offset, 213, f"{label}    /    {sum(cells)} predictions", 20, color, 700)
        for j, k in enumerate(cells):
            yy = 261 + j * 56
            f.rect(offset, yy - 10, 255, 20, "#eef2f5", 4)
            f.rect(offset, yy - 10, round(255 * k / sum(cells), 2), 20, color, 4)
            f.text(offset + 265, yy + 6, f"{k} ({k / sum(cells):.1%})", 18, INK, 600)
        f.text(
            offset,
            495,
            f"{(cells[0] + cells[3]) / sum(cells):.1%} agree",
            24,
            color,
            700,
        )
    for j in range(4):
        yy = 261 + j * 56
        f.line(97, yy, 176, PALE, 3)
        f.dot(97, yy, j // 2)
        f.dot(176, yy, j % 2)
    f.text(42, 572, "The two positions also changed individually.", 24, INK, 700)
    for j, indices in enumerate(((2, 3), (1, 3))):
        dx = (sum(alt[k] - wt[k] for k in indices)) / sum(wt)
        f.text(
            42 + j * 512,
            615,
            f"Protection at {(a, b)[j]}    {pts(dx)} points",
            21,
            TEAL if dx > 0 else OCHRE,
            700,
        )
    f.line(42, 644, 1078)
    f.text(
        42,
        678,
        f"Measured original DNA    {real[0] + real[3]} of {sum(real)} molecules with both calls agreed. {n - sum(real)} of {n} had a missing call.",
        18,
        MUTED,
    )
    f.text(
        42,
        707,
        "An independent measurement of the edited DNA is still missing.",
        17,
        MUTED,
    )
    return f.render()


def render():
    return {
        "window-cancellation.svg": cancellation(),
        "quiet-pairs.svg": diagram(),
        "agreement-R01.svg": distribution(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    for name, data in render().items():
        path = ROOT / "docs" / name
        if args.check:
            if path.read_bytes() != data.encode("utf-8"):
                raise ValueError(f"Changed figure {name}")
        else:
            path.write_text(data, encoding="utf-8")
    print(
        "Verified three comparison figures."
        if args.check
        else "Wrote three comparison figures."
    )
