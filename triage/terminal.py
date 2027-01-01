"""Review costs and misses at the terminal without the numerical dependencies."""

from fractions import Fraction as F
from .flags import data, OUT


def show(key=None):
    outcomes = data(OUT / "delivery.csv")
    if not key:
        print("Mouse model predictions    439 single substitutions in ten regions")
        print("Two later batches flagged 56 edits against the original DNA.")
        print(
            "A flag means that a pair's agreement changed by at least ten points in both.\n"
        )
        print("Plan                     Draws / full       Flags     Complete bases")
        for r in outcomes:
            if r["group"] != "R" or r["trial"] != "first16":
                continue
            label = {
                "edit": "Check individual edits",
                "control": "192 per selected edit",
                "base": "192 per whole base",
            }[r["mode"]]
            print(
                f"{label:<24} {int(r['draws']):>6,} / {int(r['baseline']):>6,}       {r['keep_pair10']}/{r['pair10']}        {int(r['multi_kept']):>3}/{r['multi']}"
            )
        print("\nAll three plans start with 16 predictions per version.")
        print("The last two can deliver full letter maps. Keeping entire bases")
        print("retained all three repeated letter contrasts. Selecting individual")
        print("edits retained one. In the other trial both retained all three.")
        print("These are replays. There are no measurements on the edits.\n")
        print("Whole-base miss   python3 -S review.py triage R04-G1103A")
        print("Mean-score miss   python3 -S review.py triage R02-A1392T")
        print("Letter contrast   python3 -S review.py letters R01-923")
        return
    key = key.upper()
    rows = [r for r in data(OUT / "local_edits.csv.gz") if r["edit"] == key]
    if len(rows) != 2:
        raise ValueError("Select a single edit, e.g. R02-A1392T")
    flags = next(r for r in data(OUT / "flags.csv.gz") if r["edit"] == key)
    paid = {
        (r["trial"], r["mode"]): r["advanced"] == "1"
        for r in data(OUT / "delivery_edits.csv.gz")
        if r["edit"] == key
    }
    labels = {"first16": "Rows 1–16", "last16": "Rows 49–64"}
    print(
        f"Mouse prediction    {key}    {flags['sites']} sites    {int(flags['pairs']):,} pairs"
    )
    print("Both 16-draw trials are scored against the same later outcomes.\n")
    print(
        "Trial          Mean       Peak      At    Mean screen   Peak screen    Whole base"
    )

    def action(x):
        return "advance" if x else "defer"

    for r in rows:
        t = r["trial"]
        print(
            f"{labels[t]:<12} {float(F(r['mean'])) * 100:>6.2f}%   {float(F(r['peak'])) * 100:>6.2f}%   {r['left']:>5}    {action(r['individual_mean'] == '1'):<13} {action(paid[t, 'edit']):<14} {action(paid[t, 'base'])}"
        )
    print("\nMean and peak are absolute site changes in percentage points.")
    print(
        "The first two rules rank single edits. The third funds all letters together."
    )
    print(
        f"{flags['pair10']} pairs reached ten points in the same direction in both later batches."
    )
    later = next((r for r in data(OUT / "followup.csv") if r["edit"] == key), None)
    if later:
        print(f"The strongest of these pairs was {later['left']} / {later['right']}.")
        if later["extra"]:
            print(
                f"At the same pair, agreement changed by {100 * float(later['change']):+.2f} points in {later['extra']} extra draws."
            )
        else:
            print("No extra draws for this edit.")
    print(
        "Agreement counts both accessible and both protected. No edited DNA was measured."
    )
