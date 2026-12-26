"""Read the mouse repeat and reference checks with Python alone."""

from patches.tables import data
from .audit import OUT


def rows(filename, **terms):
    return [
        r for r in data(OUT / filename) if all(r[k] == str(v) for k, v in terms.items())
    ]


def overview():
    (r,) = rows("summary.csv", edits=1, selection="pilot", metric="within", minimum=5)
    (z,) = rows("extra.csv", source="all", minimum=5, subset="linked")
    print("MOUSE   How often does a striking prediction last?")
    print("Among molecules protected on the left, count protection on the right.")
    print("Select at most one pair per edit. Require a 10 percentage point change.")
    print()
    for k, title in [
        ("tested", "single edits in the archive"),
        ("selected", "candidates in the first 64 model draws"),
        ("signs", "same direction in both later sets of 64"),
        ("reached", "also reached 10 points in both"),
        ("linked", "also needed paired calls to establish it in both"),
        ("require_edit", "also required the edited pair counts in both"),
        ("require_both", "also required both DNA versions' pairs in both"),
    ]:
        print(f"{r[k]:>4}   {title}")
    print(
        f"  Of those {z['total']}, {z['available']} had extra draws. {z['linked']} held up across that extra pool."
    )
    print(
        f"  Those {z['available']} come from only {z['windows']} regions. No edited DNA was measured."
    )
    print()
    print("python3 -S review.py recheck R01-A976T   # weaker with more draws")
    print("python3 -S review.py recheck R01-A923T   # still large")
    print("python3 -S review.py recheck measured    # original DNA only")


def measured():
    h = rows("reference_scores.csv", draws=192, minimum=5, panel="all", units="pairs")
    cols = {r["model"]: float(r["mae"]) for r in h}
    (coverage,) = rows("coverage.csv", draws=192, minimum=5, maximum=100, chrom="all")
    (same,) = rows("fixed_summary.csv", draws=192, panel="all")
    print(
        f"MEASURED ORIGINAL DNA   {h[0]['n']} selected pairs in {h[0]['windows']} mouse regions"
    )
    print(
        "Both site totals are known. Estimate right protection given left protection."
    )
    print("Mean absolute error on jointly readable rows, in percentage points")
    print()
    for k, label in [
        ("independent", "Treat sites as independent"),
        ("distance", "Use distance"),
        ("margins", "Distance, coverage and site frequencies"),
        ("paired", "Also use SMFNet pairing"),
    ]:
        v = cols[k]
        print(f"{label:40} {v:5.2f}   {'#' * round(v * 2)}")
    print(
        f"\nPairing saves {float(coverage['observed']):.2f} points on readable rows. Each region was held out in turn."
    )
    print(
        f"Median share readable at both sites was {float(coverage['read']):.0f}%. For ALL retained molecules,"
    )
    print(
        f"the gain can be {float(same['low']):+.2f} or {float(same['high']):+.2f} points even at the same site counts."
    )
    print("These are attainable extremes under one rule for missing site totals.")
    print("Neither completion is an estimate of what happened.")


def detail(key):
    pick = rows(
        "edits.csv.gz", edits=1, edit=key, metric="within", selection="pilot", minimum=5
    )
    if len(pick) != 1:
        raise ValueError("Use measured or a saved single edit such as R01-A976T")
    r = pick[0]
    print(f"{key}    MODEL DRAWS    {int(r['pairs']):,} eligible pairs considered")
    if r["outcome"] == "none":
        print(
            "No pair met the first-block rule. Smaller or less certain shifts can exist."
        )
        return
    i, j = r["left"], r["right"]
    print(f"Of those protected at {i}, what fraction were protected at {j}?")
    print("Block        Group min.    Change (points)   Enough to establish 10 points")
    why = {
        "below": "Below 10",
        "": "Group too small",
        "sites": "Site totals",
        "original": "Add original pairs",
        "alternative": "Add edited pairs",
        "either": "Add either version's pairs",
        "both": "Need both versions' pairs",
    }

    def line(label, h):
        change = f"{float(h['delta']) * 100:+.2f}" if h["delta"] else "?"
        print(f"{label:13} {h['n']:>8} {change:>16}      {why[h['keep']]}")

    for lab, k in [("First 64", "pilot"), ("Next 64", "second"), ("Third 64", "third")]:
        line(lab, {f: r[k + "_" + f] for f in ("n", "delta", "keep")})
    extra = rows("extra_edits.csv.gz", source="all", minimum=5, edit=key)
    if extra:
        z = extra[0]
        line(f"Extra {z['draws']}", dict(z, delta=z["target"]))
    else:
        print("No additional draws for this edit.")
    (a,) = rows("reference.csv", window=r["window"], left=i, right=j)
    print("\nMeasured ORIGINAL DNA only")
    print(
        f"{a['both']} of {a['rows']} rows readable at both sites. Left group size {a['n']}."
    )
    if a["target"]:
        print(
            f"Right protection there was {100 * float(a['target']):.1f}%. Across all rows it could span"
        )
        print(
            f"{100 * float(a['low']):.1f}% to {100 * float(a['high']):.1f}% depending on missing calls."
        )
    else:
        print("The within-group rate is unresolved.")
    print("The edited sequence has no matching experimental measurement.")


def show(key=None):
    if key is None:
        overview()
    elif key == "measured":
        measured()
    else:
        detail(key)
