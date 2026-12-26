"""Read the measured short-span comparison in a text-only terminal."""

from .tables import OUT, data, require
from .within import split

TITLES = {
    "site": "One position",
    "pair": "Up to two positions",
    "short": "15 bases",
    "long": "147 bases",
    "flanked": "15 with open flanks",
    "count": "Whole-window count",
    "full": "Any increasing rule",
}


def interval(a, b, sign=1):
    if sign < 0:
        a, b = -float(b), -float(a)
    x, y = (f"{100 * float(z):+.1f}" for z in (a, b))
    return x if x == y else f"{x} to {y}"


def heading():
    print("MEASURED HUMAN DNA    Do stretches reveal differences we missed?")
    print("In 236 regions we used 16 molecules per version to pick each label.")
    print("Different molecules then checked the predicted direction.\n")
    print(f"{'What we read':<22} {'Early':>7} {'Check, points':>18} {'Flags':>7}")
    for r in data(OUT / "summary.csv"):
        print(
            f"{TITLES[r['family']]:<22} {100 * float(r['early']):>+6.1f} {interval(r['lo'], r['hi']):>19} {r['flags']:>7}"
        )
    sites = [
        r for r in data(OUT / "field.csv") if int(r["flag"]) and r["family"] == "site"
    ]
    print("\nPositive means the difference followed the early prediction.")
    print("Ranges allow both readings of every missing call. Flags adjust for")
    print("all seven searches in all regions and require both orientations.")
    print("All flags fall in the same three regions as the single positions.")
    print("   " + "     ".join(r["region"] for r in sites))
    print("\n14-11    One position agreed with the short label on 61 of 62 reads.")
    print(" 7-14    The position totals alone even allow the direction to flip.")
    print(" model   Did saved SMFNet profiles locate a change?")
    print(" links   What disappears when we separate the marks?")
    print("\nTry   python3 -S review.py patches 14-11")
    print("      python3 -S review.py patches model")


def forecast():
    print("SAVED SMFNET PROFILES    Could they locate a change on measured DNA?")
    print("Pick a 15-base span from DNA alone. Compare the same label on the")
    print("opposite side at a similar distance. Positive means the selected")
    print("span did better in the predicted direction, in percentage points.\n")
    print(f"{'Choice':15}{'Panel':>13}{'N':>5}{'Selected':>16}{'Advantage':>18}")
    for r in data(OUT / "locations.csv"):
        if r["family"] != "short" or r["panel"] not in ("initial", "additional"):
            continue
        title = "Threshold" if r["rank"] == "independent" else "Mean shift"
        print(
            f"{title:15}{r['panel']:>13}{r['n']:>5}{interval(r['lo'], r['hi']):>16}{interval(r['gain_lo'], r['gain_hi']):>18}"
        )
    print("\nThreshold uses the predicted rate at each position and assumes")
    print("independence to rank spans. Mean shift ranks by the average change.")
    print("Ranges cover missing calls only. The two panels share one study.")
    print("\nThe threshold advantage faded on the additional regions. Changing")
    print("the ranking rule changes the answer. Treat these as exploratory.")
    print("Example    python3 -S review.py patches 1-30")


def display(num, den):
    return f"{num}/{den}" if den else "no rows"


def linkage():
    gaps = next(
        r
        for r in data(OUT / "gaps.csv")
        if r["panel"] == "additional" and r["family"] == "short"
    )
    print("MEASURED HUMAN DNA    What disappears when we separate the marks?")
    print("In each 15-base stretch, count a molecule as LOW if fewer than half")
    print("the selected positions show protection. Keep each version separate.")
    print(f"Average within regions, then over {gaps['n']} regions.\n")
    for key, label in (
        ("observed", "Marks on their own molecules"),
        ("shuffled", "Same counts, mixed molecules"),
    ):
        a, b = [100 * (1 - float(gaps[key + "_" + v])) for v in ("high", "low")]
        print(f"{label:30} {'#' * round(a + b):30} {a:.2f} - {b:.2f}%")
    print("Each # is half a percentage point. Ranges allow missing calls.")
    print("Mixing is a calculation from the real counts. It discards the link")
    print("between marks on the same molecule. Both bars use measured data.")
    print("\nCan we predict the pattern from DNA?  Root mean squared error, points")
    print("                                   How common    Version difference")
    scores = [r for r in data(OUT / "performance.csv") if r["family"] == "short"]
    for name, title in (
        ("independent", "Independent positions"),
        ("calibrated", "Adjusted average"),
        ("mix", "Shared or independent"),
    ):
        items = [
            r
            for r in scores
            if r["baseline"] == ("independent" if name == "mix" else name)
        ]
        x, y = [
            100 * float(r["mix_rmse" if name == "mix" else "other_rmse"]) for r in items
        ]
        print(f"{title:<34} {x:>9.2f} {y:>20.2f}")
    print("We fitted the adjustments on 44 other regions from the same study.")
    print("The shared model helps with frequency versus independence. The")
    print("adjusted average comes close. Both give similar errors for changes.")
    print("These forecasts use position scores from SMFNet and our own rules.")


def one(key):
    rows = [r for r in data(OUT / "within.csv.gz") if r["region"] == key]
    require(len(rows) == 2, "Use a region code such as 14-11, 7-14 or 1-30, or model")
    r = rows[0]
    field = r["panel"] == "field"
    source = "earlier molecules" if field else "the saved DNA-only profile"
    print(f"MEASURED HUMAN DNA    {key}    Selected by {source}")
    print(
        f"15 bases from {int(r['left']):+} to {int(r['right']):+} relative to the variant."
    )
    print(
        f"Label a molecule high if at least {r['threshold']} of {r['sites_count']} sites show protection."
    )
    lead = int(r["anchor_position"])
    versions = []
    for version in ("ref", "alt"):
        versions.append(
            tuple(map(sum, zip(*(split(x[version]) for x in rows), strict=True)))
        )
    print(f"\n{'High among complete reads':<34} {'Reference':>11} {'Alternative':>13}")
    for name, i, j in (
        ("All complete molecules", 0, 4),
        (f"Position {lead:+} accessible", 0, 2),
        (f"Position {lead:+} protected", 2, 4),
    ):
        print(f"{name:<34}", end="")
        for a, w in zip(versions, (12, 14)):
            print(display(sum(a[i + 1 : j : 2]), sum(a[i:j])).rjust(w), end="")
        print()
    residuals = {
        a["control"]: a for a in data(OUT / "residuals.csv") if a["region"] == key
    }
    link = residuals["sites"]
    n = int(link["n"])
    print(
        f"\nPosition {lead:+} alone agrees with the label on {n - int(link['disagree'])} of {n} reads."
    )
    if int(link["incomplete"]):
        print(
            f"{link['incomplete']} additional reads lack calls. The ranges below include them."
        )
    else:
        print("Every check read has a call at each selected position.")
    path = "field.csv" if field else "forecast.csv"
    score = next(
        q
        for q in data(OUT / path)
        if q["region"] == key
        and q["family"] == "short"
        and q.get("target", "selected") == "selected"
        and q.get("rank", "independent") == "independent"
    )
    sign = int(r["sign"])
    print("\nChange in high frequency, alternative minus reference, in points.")
    print("Each read orientation gets equal weight. The counts above pool them.")
    print(
        "  Keeping molecules together      " + interval(score["lo"], score["hi"], sign)
    )
    print(
        "  Keeping only position totals    "
        + interval(score["site_low"], score["site_high"], sign)
    )
    if float(score["site_low"]) < 0 < float(score["site_high"]):
        print("  Those totals alone allow either direction.")
    elif float(score["site_low"]) > 0 or float(score["site_high"]) < 0:
        print("  Those totals alone already fix the direction.")
    if field and int(score["ties"]) > 1:
        print(
            f"\n{score['ties']} placements tied in the early sample. Measured toward each"
        )
        print(
            "pick's own prediction, the later change ranged over "
            + interval(score["tie_low"], score["tie_high"])
            + " points."
        )
    print("\nCan we explain the count after allowing each position to change?")
    print("Keep each position total and the pooled patterns by orientation.")
    preferred = "alternative" if sign > 0 else "reference"
    print(f"Count high labels on the {preferred} version among complete reads.")
    if int(link["possible"]) == 1:
        print(f"Only {link['observed']} is possible. This question has no test here.")
    else:
        print(
            f"Possible counts span {link['feasible_min']} to {link['feasible_max']}. Expected {float(link['expected']):.2f}. Observed {link['observed']}."
        )
        print(
            f"One-sided conditional p   {float(link['complete_p']):.4g}    before multiple testing"
        )
    print("\nThe versions occur naturally. A high label cannot identify a protein.")


def show(key=None):
    if key is None:
        heading()
    elif key == "model":
        forecast()
    elif key == "links":
        linkage()
    else:
        one(key)
