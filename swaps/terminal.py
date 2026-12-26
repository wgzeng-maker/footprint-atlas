"""Read measured reporter examples and the two edge screens without any packages."""

from pathlib import Path
from patches.tables import data

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "swaps" / "results"
TIMES = {
    "0": "Untreated",
    "1": "Spin-down",
    "10": "10 min",
    "30": "30 min",
    "120": "2 h",
    "480": "8 h",
    "1440": "24 h",
    "2880": "48 h",
}


def block(series, level):
    return {
        (r["background"], r["rep"]): r
        for r in data(OUT / "block8.csv")
        if r["series"] == series and r["level"] == str(level) and r["view"] == "gapped"
    }


def dose():
    h = block("dose", 1000)
    r = h["2", "1"]
    print("MEASURED REPORTERS    One block replaced, 7 to 8 intact sites")
    print("Background 2, 24 hours, 1,000 ng/mL, first replicate. Offsets 533 and 554.")
    print("Count reads unmarked at BOTH positions. Only the denominator changes.")
    print()
    print("Denominator           7 intact            8 intact        Change (points)")
    for label, k, shift in [
        ("Both readable", "readable", "observed"),
        ("Left unmarked", "left", "within"),
    ]:

        def value(side):
            x, y = int(r[side + "_joint"]), int(r[side + "_" + k])
            return f"{x}/{y} {100 * x / y:4.1f}%"

        print(
            f"{label:16} {value('before'):>17}   {value('after'):>17}     {100 * float(r[shift]):+6.2f}"
        )
    print("\nThe left group expanded faster than the count unmarked at both.")
    print("The second row in each DNA background, in percentage points")
    for b in ("1", "2"):
        print(
            f"   Background {b}     "
            + "   ".join(
                f"Rep {i}  {100 * float(h[b, i]['within']):+6.2f}" for i in ("1", "2")
            )
        )
    print("Different constructs and reads. Unmarked is a clue to protection.")
    print(
        "Three of four simultaneous read intervals exclude zero. See swaps/README.md."
    )
    print("python3 -S review.py swaps time     # look across the main series")
    print("python3 -S review.py swaps links    # check association beyond site totals")


def timing():
    print("MAIN SERIES   Change at 554 among reads unmarked at 533, 7 to 8 sites")
    print("Percentage points for each replicate. Separate collections of reads.")
    print("                       Background 1      Background 2")
    print("Collection             Rep 1   Rep 2     Rep 1   Rep 2")
    for t, label in TIMES.items():
        rows = block("main", t)

        def pair(b):
            return " ".join(
                f"{100 * float(rows[b, rep]['within']):+7.2f}" for rep in ("1", "2")
            )

        print(f"{label:20} {pair('1')}   {pair('2')}")
    print("\nPositive means more unmarked right ends within the left group.")
    print("The signs split at the 8, 24 and 48 hour collections.")
    print("These are different samples from the dose check. Timing between samples")
    print("is unresolved. The pilot did not clearly repeat the 24-hour split.")


def network():
    z = [r for r in data(OUT / "edges.csv") if r["pass_both"] == "True"]
    u = [
        r
        for r in data(OUT / "baseline.csv.gz")
        if r["series"] == "main"
        and r["baseline"] == "0"
        and r["comparison"] == "480"
        and int(r["passed"])
    ]
    print("MEASURED REPORTERS    Changes in association of two unmarked calls")
    print("An arrow connects a replacement to a pair of readout positions.")
    print("8 h, requiring agreement across both series and both mappings")
    for r in z:
        label = "fell" if int(r["gapped"]) < 0 else "rose"
        print(
            f"  B{r['background']}   replace {r['slot']}  ->  block {r['target']} ({r['left']}, {r['right']})   odds ratio {label}"
        )
    print("This change also appears before induction.")
    print("\n8 h relative to untreated, main series only")
    errors = data(OUT / "error_controls.csv")
    for r in u:
        trial = min(
            float(a["rate"])
            for a in errors
            if all(a[k] == r[k] for k in ("background", "slot", "target"))
        )
        print(
            f"  B{r['background']}   replace {r['slot']}  ->  block {r['target']} ({r['left']}, {r['right']})   fragile at {trial * 100:.3f}%"
        )
    print("Both readouts are in unchanged scrambled blocks. Tiny fractions of")
    print("adversarial errors can break the test. Neither passed again at 24 h")
    print("in the same background. These screens assume independent reads.")


def reuse():
    rows = [
        r
        for r in data(ROOT / "reuse" / "results" / "primary.csv")
        if r["background"] == "both" and r["view"] == "gapped" and r["mode"] == "full"
    ]
    print("MEASURED REPORTERS   How well can two-hour pairing predict eight hours?")
    print("Supply the eight-hour percentages. Estimate how often BOTH are marked.")
    print("Root mean squared error in points, range across four comparisons")
    print("                                Separate   Common odds   Exact earlier pair")
    for kind, label in [
        ("bridge", "Motif edge and promoter"),
        ("same", "Edges of the same motif"),
    ]:

        def span(model):
            z = [
                float(r["rmse"])
                for r in rows
                if r["model"] == model and r["kind"] == kind
            ]
            return f"{min(z):.2f}-{max(z):.2f}"

        print(
            f"{label:28}   {span('independent'):>9}     {span('common'):>9}        {span('early'):>9}"
        )
    print("Lower is better. One average association did much of the work at")
    print("the same motif. Reusing the earlier bridge made every comparison worse")
    print("than using only the separate percentages. This is a mark-level check.")


def show(key=None):
    actions = {None: dose, "links": network, "time": timing}
    if key not in actions:
        raise ValueError("Use swaps, swaps time or swaps links")
    actions[key]()
