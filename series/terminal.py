"""Read the archived multi-version comparisons with just the standard library."""

from patches.tables import data
from .study import OUT


def pct(x):
    return f"{100 * float(x):.2f}%"


def interval(row, name="shared"):
    return pct(row[name + "_lo"]) + " to " + pct(row[name + "_hi"])


def overview():
    human = {
        r["method"]: r
        for r in data(OUT / "scores.csv")
        if r["sample"] == "all" and r["where"] == "changed"
    }
    print("Can other versions of this DNA tell us how two positions overlap?")
    print("Every method gets the two percentages. We hide the fraction with both.")
    print("\nMeasured human reporters at 8 h    72 replacements across four samples")
    print("Mean absolute error in percentage points. Lower is better.\n")
    for key, label in (
        ("free", "Middle of the possible range"),
        ("previous", "One earlier DNA version"),
        ("pairs", "Nine versions, two at a time"),
        ("shared", "Nine versions, one shared ranking"),
        ("motif_odds", "Group by intact or scrambled motif"),
    ):
        print(f"  {label:<41}{float(human[key]['mae_pp']):5.2f}")
    hits = human["shared"]["hits"]
    print(
        f"\nThe shared range included the measured overlap {hits} of {human['shared']['n']} times."
    )
    print("These are consistency bounds. They have no guaranteed coverage on new data.")
    mouse = {
        (r["batch"], r["method"]): r
        for r in data(OUT / "mouse_scores.csv")
        if r["group"] == "dense" and r["outcome"] == "joint"
    }
    print(
        "\nMouse model predictions    206 selected edits in 10 densely sampled regions"
    )
    print("Mean absolute error in percentage points    Second     Third")
    for method, label in (
        ("shared", "Shared ranking"),
        ("mean_odds", "Average pairing across training versions"),
    ):
        a, b = [float(mouse[s, method]["edit_mae_pp"]) for s in ("second", "third")]
        print(f"  {label:<41}{a:6.2f}    {b:6.2f}")
    print("\nUse the simple estimates first. No edited mouse samples were measured.")
    print(
        "Try python3 -S review.py series B1-2 or python3 -S review.py series W50-C1093A"
    )


def show(key=None):
    if not key:
        return overview()
    reporter = [
        r
        for r in data(OUT / "hidden.csv.gz")
        if r["where"] == "changed" and key == r["background"] + "-" + r["block"]
    ]
    if reporter:
        print(f"{key}    Measured reporter, 8 h    Both ends unmarked")
        print(
            "Hide one version. Supply its two individual rates. Train on the other replicate."
        )
        for r in reporter:
            n = int(r["reads"])
            x, y, q = [round(n * float(r[k])) for k in ("left", "right", "observed")]
            print(
                f"\n  {r['sample']}    {n} readable    left {x}    right {y}    both {q}"
            )
            print(f"  Site totals alone    {interval(r, 'free')}")
            print(
                f"  Shared ranking       {interval(r)}    Measured {pct(r['observed'])}"
            )
            extra = (
                "no match, used all nine"
                if not int(r["same_state"])
                else f"{r['same_state']} matching versions"
            )
            print(f"  Motif estimate       {pct(r['motif_odds'])}    {extra}")
        print("\nUnmarked DNA can reflect protection or missed labeling.")
        return
    edits = {r["edit"]: r for r in data(OUT / "edits.csv")}
    if key not in edits:
        raise ValueError("Use a saved single edit or reporter block B1-1 to B2-9")
    r = edits[key]
    print(f"{key}    Predicted mouse DNA")
    if not r["left"]:
        print("No pair qualified in the first 64 draws. No prediction was scored.")
        return
    print(f"Positions {r['left']} and {r['right']}. Hide all edits to the same base.")
    print(
        f"Train on the original and {r['training_edits']} other edits in the opposite batch."
    )
    for x in data(OUT / "mouse.csv.gz"):
        if x["edit"] != key:
            continue
        print(
            f"\n  {x['batch'].capitalize()} batch    64 draws    protected left {x['left_n']}    right {x['right_n']}"
        )
        print(f"  Shared ranking    {interval(x)}")
        print(f"  Average pairing   {pct(x['mean_odds'])}")
        print(
            f"  Hidden answer     {x['both_n']} of 64 protected at both sites ({pct(x['observed'])})"
        )
    print(
        "\nBoth methods use the two individual rates for the edited DNA. Model draws only."
    )
