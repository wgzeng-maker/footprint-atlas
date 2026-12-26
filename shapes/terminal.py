"""Archived results in a plain terminal, including all possible edited pairings."""

from collections import Counter
import csv
from math import comb, isqrt
from pathlib import Path

from association.terminal import inputs
from footprint_atlas import within_view as view

OUT = Path(__file__).resolve().parent / "results"


def read(stem, **where):
    with (OUT / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == v for k, v in where.items())
        ]


def one(stem, **where):
    (r,) = read(stem, **where)
    return r


def number(x):
    if not x:
        return None
    return int(x) if x.isdigit() else float(x)


def frequencies(r, measured):
    """Count all nine possible pairs, allowing for one or two unknown readings."""

    def event(code, target):
        return "x" if code == 0 else str(int(code - 1 == target))

    x, y = measured[r["x"]], measured[r["y"]]
    obs = Counter(
        event(a, r["x_event"]) + event(b, r["y_event"])
        for a, b in zip(x, y, strict=True)
    )
    outcomes = ("00", "01", "10", "11")
    cells = [obs[s] for s in outcomes + ("0x", "1x", "x0", "x1", "xx")]
    if sum(cells) != r["measured"] or sum(cells[:4]) != r["complete"]:
        raise ValueError("Measured coverage changed")

    def minimum(mask):
        compatible = {k for i, k in enumerate(outcomes) if not (mask & (1 << i))}
        return sum(
            count
            for s, count in obs.items()
            if not any(
                all(a == "x" or a == b for a, b in zip(s, k, strict=True))
                for k in compatible
            )
        )

    # For any set, count measured molecules that have no completion outside
    # the set. Maximize the discrepancy from the simulated probability.
    def difference(mask):
        predicted = sum(r["w" + k] for i, k in enumerate(outcomes) if mask & (1 << i))
        return minimum(mask) * r["n"] - predicted * len(x)

    return dict(cells=cells, gap=max(map(difference, range(16))) / (len(x) * r["n"]))


def archive():
    scores = {
        r["window"] + "-" + r["edit"]: r for r in read("within", stage="combined")
    }
    groups = {}
    for g in read("groups"):
        groups[g["edit"], g["stage"], int(g["group"])] = {
            k: number(v) for k, v in g.items() if k not in ("edit", "stage")
        }
    _, measured = inputs()
    edits = []
    for z in read("nominated"):
        name = z["window"]
        tag = z["edit"]
        key = name + "-" + tag
        ordered = int(z["ordered"])
        size = (1 + isqrt(4 * ordered + 1)) // 2
        r = dict(
            window=name,
            edit=key,
            tag=tag,
            base=int(tag[1:-1]),
            sites=size,
            ordered=ordered,
            qualified=int(z["qualified"]),
            status="no selection",
        )
        if r["qualified"]:
            a = {
                k: number(v)
                for k, v in scores[key].items()
                if k not in ("window", "edit", "stage")
            }
            stage = "extended" if a["n"] > 128 else "original"
            detail = frequencies(a, measured[name])
            for k in (
                "measured",
                "complete",
                "measured_q",
                "low",
                "high",
                "guaranteed",
            ):
                detail[k] = a.pop(k)
            r.update(a, original=detail, groups=[groups[key, stage, g] for g in (0, 1)])
            r["status"] = (
                "row candidate"
                if a["candidate"]
                else "signs only"
                if a["signs"]
                else "did not repeat"
            )
        view.annotate(r)
        edits.append(r)
    return dict(source="archive", guard=5, edits=edits)


def show(key=None, joint=None):
    key = key.upper() if key else None
    window = key if key and "-" not in key else None
    view.display(archive(), None if window else key, window, joint)
    if not key:
        print("Try   python3 -S review.py within R02-G1404T --joint 1768")


def overview(key=None):
    print("HOW MANY WAYS DID THE PREDICTED PATTERNS CHANGE?")
    print("  Original and single-edit predictions on the same verified sites.")
    print("  Each window gets its own main direction from the first 64 draws.")
    print("  The next 128 estimate the fraction of change along that direction.")
    if key:
        name = key.upper()
        values = read("windows", window=name, guard="5")
        if not values:
            raise ValueError("Expected an archived window such as R02 or W13")
        z = values[0]
        p = int(z["sites"])
        print(
            f"\n  {name}    {int(z['versions']) - 1} edits    {p} retained sites    {comb(p, 2):,} pairs"
        )
        print(
            f"  {z['complete']} of {z['wt_reads']} original measured molecules cover every retained site."
        )
        print("  Representation      Signal    One direction    Two directions")
        for z in values:

            def fmt(k):
                return view.percent(number(z[k])) if z[k] else "unresolved"

            print(
                f"  {z['view']:<15} {float(z['signal']):>10.3f} {fmt('one'):>16} {fmt('two'):>17}"
            )
        print("  Signal is estimated mean squared change in percentage points.")
        print(
            "  A weak signal can give estimates outside 0 to 100%. These are left visible."
        )
        print(f"\n  To see all single edits    python3 -S review.py within {name}")
        return
    print("\n  Panel                         Sites     Pairs     Whole    Higher")
    for label, panel, group in (
        ("W   100 windows", "W", "all"),
        ("R    10 dense windows", "R", "all"),
        ("R     9 without R01", "R", "no_R01"),
    ):
        z = {
            r["view"]: float(r["one"])
            for r in read("pooled", panel=panel, guard="5", group=group)
        }
        print(
            f"  {label:<25}"
            + "".join(f"{z[v]:>10.1%}" for v in ("sites", "pairs", "whole", "higher"))
        )
    thin = one("thin", guard="5", view="whole", edits="all", group="R")
    print(
        f"\n  Using only two edits per R window raises the whole estimate to {float(thin['fraction']):.1%}."
    )
    print("  A small panel can make the response look artificially simple.")
    print(
        "  These are shares of weighted signal. They do not count recovered molecules."
    )
    print("  Sites track individual frequencies. Pairs track agreement at two sites.")
    print(
        "  Whole uses all orders with decreasing weight per subset. Higher starts at three."
    )
    print("\n  Inspect a window   python3 -S review.py shapes R02")
    print("  Inspect an edit    python3 -S review.py within R02-G1404T")


def versions():
    print("DO WE NEED A DIFFERENT PAIRING FORECAST FOR EACH DNA VERSION?")
    print("  Two public mouse strains. Four sites per region. Six pairs per site set.")
    print(
        "  Given both site totals, predict how often the marks fall on the same fragment."
    )
    print(
        "  Each step adds one feature. A positive score means it helped on other regions."
    )
    print(
        "  Scores in bits per overlap count. Brackets give a 95% region bootstrap range."
    )
    print(
        "\n  Added information                     Library CII                  Library CI"
    )
    for label, a, b in (
        ("Distance between sites", "spacing", "constant"),
        ("Shared SMFNet pairing", "common", "spacing"),
        ("DNA-version difference", "specific", "common"),
    ):
        values = []
        for lib in ("CII", "CI"):
            t = one(
                "spacing_scores",
                strict="0",
                library=lib,
                chrom="0",
                method=a,
                baseline=b,
            )
            values.append(
                f"{float(t['gain']):+.4f} [{float(t['low']):+.4f}, {float(t['high']):+.4f}]"
            )
        print(f"  {label:<23} {values[0]:>26}   {values[1]:>26}")
    print("\n  Distance helped in both libraries. The extra gain from knowing the")
    print(
        "  DNA version remains unresolved. The two DNA versions can differ at many bases."
    )
    print("  These are separate data from the simulated single edits.")
    print("\n  How different were the two forecasts to begin with?")
    for lib in ("CII", "CI"):
        t = one(
            "transfer_mouse", strict="0", library=lib, target="both", control="other"
        )
        print(
            f"    {lib:<3}   {float(t['optimal']):.2%} average best guess under the two proposed laws."
        )
    print("  This is a model calculation for one pair count with equal prior odds.")
    print("  A random guess gets 50%. It is not a measured classification accuracy.")
