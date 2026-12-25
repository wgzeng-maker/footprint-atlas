"""Read the saved coverage and masking diagnostics without numerical packages."""

from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent / "results"


def load(name):
    with (ROOT / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def number(x):
    return f"{100 * float(x):.1f}"


def display(edit=None):
    if edit is None:
        return overview()
    case = next(
        (r for r in load("masks") if r["edit"] == edit and r["setting"] == "default"),
        None,
    )
    if case is None:
        raise ValueError("Choose a saved edit such as R01-G922T")
    original = next(
        r
        for r in load("windows")
        if r["window"] == case["window"] and r["setting"] == "default"
    )
    print(edit, "  SIMULATED MOUSE EDIT    Original DNA measured separately")
    if case["status"] != "available":
        print("The group map is unresolved at the default settings.")
        return
    subset = next(r for r in load("spanning") if r["edit"] == edit)
    extra = next(
        (r for r in load("repeat") if r["edit"] == edit and r["masks"] == "bracketed"),
        None,
    )
    print(
        f"Original experiment   {original['resolved']} of {original['rows']} molecules have a unique group."
    )
    if int(original["later_gap_numerator"]):
        print(
            f"The original prediction differs by at least {100 * float(original['later_gap_distance']):.3g} points."
        )
        print("Sampling error can contribute to this discrepancy.")
    else:
        print("The original measurements permit the predicted group shares if we")
        print("split ambiguous rows. They cannot confirm the prediction is correct.")
    print("\nHow different are the four predicted group shares, taken together?")
    print(f"  Complete predictions                {number(case['complete'])} points")
    print(
        f"  After applying all {case['masks']} masks        {number(case['low'])} to {number(case['high'])} points"
    )
    if subset["status"] == "available":
        print(
            f"  With calls on both sides ({subset['masks']})      {number(subset['bracketed_low'])} to {number(subset['bracketed_high'])} points"
        )
        if extra and extra["repeated"] != "":
            print(
                f"  On {extra['rows']} further draws per version, the same group contrast"
            )
            print(
                f"  still requires at least {number(extra['fixed_min'])} points."
                if extra["repeated"] == "True"
                else "  did not clear ten points again."
            )
    else:
        print("  Fewer than 20 original reads have calls beyond both flanks.")
    print("\nMinimum difference in points     Left     Right    Paired    Added")
    for row in load("flanks"):
        if row["edit"] != edit:
            continue
        title = {
            "complete": "Predictions",
            "all": "All masks",
            "bracketed": "Calls beyond both flanks",
        }[row["scope"]]
        print(
            f"  {title:<27}"
            + "".join(
                f"{100 * int(row[k]) / int(row['units']):9.1f}"
                for k in ("left", "right", "joint", "gain")
            )
        )
        if row["crosses_10"] == "True":
            print("    Only the paired groups reach 10 points here.")
            if row["extra_joint"]:
                print(
                    f"    In {row['extra_draws']} additional draws per version, the full difference was {number(row['extra_joint'])} points."
                )
    print("Added compares the paired labels with the larger single-side minimum.")
    print("\nEach mask hides exactly the positions missing in one original read.")
    print("The ranges let each unknown vary freely. They assume missing patterns")
    print("transfer to both versions. Selecting reads can change the population.")
    print("These are sensitivity checks on predictions. The edited DNA was unmeasured.")


def overview():
    r = next(load("summary"))
    s = next(load("subset"))
    app = next(load("mask_summary"))
    t = [k for k in load("repeat") if k["kept"] == "True" and k["masks"] == "bracketed"]
    print("ORIGINAL MOUSE MEASUREMENTS     How many labels are clear?")
    print(
        f"{int(r['resolved']):,} out of {int(r['rows']):,} ({float(r['pooled']):.1%}) have only one possible group."
    )
    print(
        f"This covers {r['windows']} regions with enough sites for the default groups.\n"
    )
    print("Width     No eligible site     No call on a molecule")
    for c in load("coverage"):
        print(
            f" {int(c['width']):>3} bp       {float(c['zero_pooled']):>6.1%}                {float(c['unread_pooled']):>6.1%}"
        )
    print("All starts over 110 regions. This measures coverage, not protein detection.")
    print("\nSAVED PREDICTIONS     Differences of at least ten points in group shares")
    print(f"  {app['initial']} of {app['available']} before hiding calls.")
    print(
        f"  {app['retained']} still guaranteed after applying all original missing-call patterns."
    )
    print(
        f"  {s['bracketed_low_edits']} of {s['edits']} using only patterns with calls beyond both flanks."
    )
    print(
        f"  Those {s['bracketed_low_edits']} edits come from {s['bracketed_low_windows']} windows. This subset can favor easier cases."
    )
    print(
        f"  {len(t)} had more draws. {sum(v['repeated'] == 'True' for v in t)} repeated the same left-flank contrast, all in R01."
    )
    single = next(
        c
        for c in load("flank_summary")
        if c["threshold"] == "10"
        and c["scope"] == "complete"
        and c["panel"] == "eligible"
    )
    limited = next(
        c
        for c in load("flank_summary")
        if c["threshold"] == "10" and c["scope"] == "bracketed"
    )
    print("\nDoes keeping the two flank labels paired add candidates at 10 points?")
    print(
        f"  Complete predictions   {single['separate']} from separate sides, {single['joint']} using both together."
    )
    print(
        f"  Calls on both sides    {limited['separate']} from separate sides, {limited['joint']} using both together."
    )
    print(
        "\nNo edited DNA was experimentally tested. The ranges cover missing data only."
    )
    print("Try   python3 -S review.py masks R01-G922T")
