"""Read the mouse results offline with the Python standard library."""

import argparse
import csv
import gzip
from pathlib import Path

from verify_patterns import example

DATA = Path(__file__).resolve().parent / "results"


def rows(name):
    path = DATA / name
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as f:
        yield from csv.DictReader(f)


def report():
    change = next(rows("summary.csv"))
    repeat = next(rows("association.csv"))
    print("MOUSE    Two libraries from the same cell line\n")
    print("Does the same direction show up in a second library?")
    for name, x in [
        ("Protection at two sites goes together", repeat),
        ("That relationship differs by DNA version", change),
    ]:
        n = int(x["variable_validation"])
        print(f"  {name:<43}{x['agree']:>3} of {n}")
    print("  Each question selects its own pair per region in the first library.")
    print("  Counts exclude cases with no variation left in the second.\n")
    print(
        f"Individual links    {int(change['eligible']):,} pairs had enough readings to enter."
    )
    print(f"  Best possible p given the margins  {float(change['attainable']):.3g}")
    print(f"  Required p after correction        {float(change['threshold']):.3g}")
    print("  No pair could pass this rule with these counts held fixed.")
    print("  A change could still exist.\n")
    print("Four-site compression    How many groups allow more than one answer?")
    for mode, label in [
        ("pairs", "Keep all six pair tables"),
        ("pairs_totals", "Also keep molecule totals"),
    ]:
        x = [
            r
            for r in rows("beyond_groups.csv")
            if r["fixed"] == mode and r["filter"] == "primary"
        ]
        print(f"  {label:<40}{sum(int(r['histograms']) > 1 for r in x):>3} of {len(x)}")
    print("  See a measured example with  python3 -S replication/review.py example")


def show_example():
    pos, patterns = example()
    print("MOUSE    Region 22, B6, library CI    10 measured molecules")
    print(
        "All six pair tables and all row totals are identical in these two explanations."
    )
    print("Six identical rows are set aside. The other four look like this.\n")
    print("              Measured                 Also possible")
    print("Offset   " + "  ".join(["".join(f"{i:5d}" for i in pos)] * 2))
    for i, pair in enumerate(zip(*patterns, strict=True), 1):
        text = [
            "".join(f"{x:>5}" for x in f"{w:04b}".translate(str.maketrans("10", "Po")))
            for w in pair
        ]
        print(f"Read {i:<3} " + "  ".join(text))
    print("\nP = protected call    o = accessible call    Offsets in bases")
    print("The right side is a mathematical alternative. It was never measured.")
    print("For example, the single P in the top row is at a different position.")


def show_pair(key):
    r = next(
        (
            r
            for r in rows("pairs.csv.gz")
            if tuple(int(r[k]) for k in ("locus", "left", "right")) == key
        ),
        None,
    )
    if r is None:
        raise ValueError(
            "Pair absent from the depth-qualified grid. Use ordered offsets."
        )
    print(f"MOUSE    Region {key[0]}    offsets {key[1]:+d} and {key[2]:+d} bases")
    print("P = protected call    o = accessible call\n")
    print("                      oo    oP    Po    PP")
    for lib in ("CII", "CI"):
        for version in ("B6", "CAST"):
            values = [r[f"{lib}_{version}_{x}"] for x in ("oo", "oP", "Po", "PP")]
            print(f"  {lib:<7}{version:<9}" + "".join(f"{x:>6}" for x in values))
    print("\nTest of a change in association in both libraries")
    print("  Observed p          ", r["repeated"])
    print("  Smallest possible p ", r["attainable"])
    print("  Required p          ", next(rows("summary.csv"))["threshold"])


def shape():
    print("MOUSE    Does SMFNet predict which arrangements occurred?\n")
    print("Gain over control in log units per region. Intervals resample 66 regions.")
    print("  Evaluation   Control                         Gain     95% interval")
    for test in ("CI", "CII"):
        for filename, key, name in [
            ("challenge.csv", "expanded", "Spacing of all six pairs"),
            ("challenge.csv", "pairwise", "Model pair tables only"),
            ("shape.csv", "shared", "Same forecast for both"),
        ]:
            r = next(
                r
                for r in rows(filename)
                if r["test"] == test
                and r["filter"] == "primary"
                and r["against"] == key
            )
            a, b, c = [float(r[k]) for k in ("mean_gain", "lower", "upper")]
            print(f"  {test:<13}{name:<28}{a:>8.3f}  [{b:+.3f}, {c:+.3f}]")
    print(
        "\nPositive favors the matched model. The two directions reuse the same regions."
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "mode",
        choices=["summary", "example", "pair", "shape"],
        nargs="?",
        default="summary",
    )
    ap.add_argument(
        "positions", type=int, nargs="*", help="For pair, give region and two offsets"
    )
    a = ap.parse_args()
    if a.mode == "pair":
        if len(a.positions) != 3:
            ap.error("Try pair 22 -55 -37")
        try:
            show_pair(tuple(a.positions))
        except ValueError as e:
            ap.error(str(e))
    elif a.positions:
        ap.error("Numbers only apply to pair mode")
    else:
        {"summary": report, "example": show_example, "shape": shape}[a.mode]()


if __name__ == "__main__":
    main()
