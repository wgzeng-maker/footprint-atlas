"""A short offline project review. Uses only the Python standard library."""

import argparse
from molecules import show
from records_io import OUTPUT, INPUT, read_csv


def one(name, **criteria):
    (result,) = (
        r
        for r in read_csv(OUTPUT / name)
        if all(r[k] == v for k, v in criteria.items())
    )
    return result


def status():
    reference = one("ont_summary.csv", group="all")
    hybrid = one("dual_fragments.csv", subset="primary")
    narrow = one("prediction_summary.csv", mode="eligibility")
    broad = one("prediction_summary.csv", mode="eleven")
    print("FOOTPRINT ATLAS   |   Study review\n")
    print("Which DNA edits change the protection pattern on a molecule?")
    print("First check whether the edit also changes what we can measure.\n")
    print("Measured mouse DNA")
    print(
        f"  {int(reference['single_mark']):,} of {int(reference['breaks']):,} breaks relied on one accessible mark."
    )
    print(
        f"  {int(reference['hidden_multi_breaks']):,} more relied on two marks that share one DNA letter."
    )
    print("  The second count is a filtering test on unchanged measurements.\n")
    print("Two DNA versions from the same mouse cell line")
    print("  Keeping only shared sites would hide an observed mark on")
    print(
        f"  {hybrid['erased']} of {hybrid['protected']} eligible fragments. These are raw marks."
    )
    print("  The short fragments rarely resolve the full footprint.\n")
    print("SMFNet predictions")
    print(
        f"  {narrow['affected']} of 32 selected edits changed how an existing site is readable."
    )
    print(
        f"  {32 - int(narrow['within_kept'])} direction becomes uncertain if we withhold those values."
    )
    print(
        f"  {32 - int(broad['within_kept'])} directions become uncertain in the wider 11-base check."
    )
    print("  No edited DNA was measured. None passed the original correction.\n")
    print("Decision   Keep the warnings. Seek matched data before scaling up.")
    print("Try        python3 -S visibility/review.py example")
    print("           python3 -S visibility/review.py hybrid")
    print("           python3 -S visibility/review.py fragment 1815")
    print("           python3 -S visibility/review.py network R06")


def example():
    region = "chr17:33513079-33515193"
    seq = next(
        r["context"]
        for r in read_csv(INPUT / "contexts.csv.gz")
        if r["region"] == region
    )
    seen = [
        r
        for r in read_csv(OUTPUT / "ont_events.csv.gz")
        if r["region"] == region
        and r["edit_position"] == "754"
        and r["separator"] == "755"
    ]
    context = seq[754 - 510 : 757 - 510]
    e = seen[0]
    print("WHY WOULD A MEASUREMENT DISAPPEAR?\n")
    print(
        "Experiment    "
        + " ".join(context)
        + "   The enzyme can mark C because G is beside it."
    )
    print(
        "What if       "
        + " ".join("A" + context[1:])
        + "   The C stays. Its labeling site is gone.\n"
    )
    print("The second sequence is hypothetical. Only the first was measured.")
    print("If we kept only positions readable on both sequences, we would")
    print("discard the measurement at 755 from the original molecule.\n")
    print(f"Reference read {e['read']}       {e['left']}   755   {e['right']}")
    print("Observed                P     o     P     two protected stretches")
    print("Delete position         P     -     P     one apparent stretch")
    print("Keep as unknown         P     ?     P     either fits\n")
    print("P means protected. The o is the measured accessible mark.")
    print(
        f"This is a deliberately sensitive example. The site mattered on {len(seen)} reads."
    )
    print("The original measurement stays in the dataset.")


def hybrid():
    main = one("dual_fragments.csv", subset="primary")
    tight = one("dual_fragments.csv", subset="tight")
    short = one("dual_fragments.csv", subset="short_complete")
    print("TWO NATURAL DNA VERSIONS   |   Short-read mouse data\n")
    print(f"  {main['total']:>5}   selected fragments")
    print(f"  {main['exposed']:>5}   have observed neighbors around an extra target")
    print(f"  {main['protected']:>5}   have protection at both neighbors")
    print(f"  {main['erased']:>5}   also have an accessible mark between them")
    print(f"  {main['unresolved']:>5}   has an unknown middle reading\n")
    print("We used both enzyme targets. The earlier GCH-only rule found")
    print("14 of 179. Ten of those 14 still show a hidden interruption.")
    print(
        "To see why one changed, run python3 -S visibility/review.py fragment 1815.\n"
    )
    print(
        f"The stricter filter retained {tight['erased']} examples out of {tight['protected']} opportunities."
    )
    print(
        f"Shorter libraries showed {short['erased']} more out of {short['protected']}, both at one locus."
    )
    print("These libraries share a hybrid cell line. This is a filtering check.")
    print("We cannot isolate a biological effect of a particular mutation here.")


def change(r):
    a, b = float(r["within_min"]), float(r["within_max"])
    return f"{a:+.1%}" if a == b else f"{a:+.1%} to {b:+.1%}"


def network(window):
    rows = {}
    for r in read_csv(OUTPUT / "selected.csv"):
        if r["window"] == window:
            rows.setdefault(r["version"], {})[r["mode"]] = r
    if not rows:
        windows = sorted({r["window"] for r in read_csv(OUTPUT / "selected.csv")})
        raise ValueError("Choose a window from " + ", ".join(windows))
    print("MODEL PREDICTIONS   |   " + window)
    print("Change in the share joined, among draws with two long labels.")
    print("Numbers below are differences in percentage points.\n")
    for key, values in rows.items():
        base = values["recorded"]
        print(
            f"  {key}   ->   {base['left']} and {base['right']}   {change(base).replace('%', ' pp')}"
        )
        for m, label in (
            ("eligibility", "Changed labeling context"),
            ("eleven", "Within five bases"),
        ):
            r = values[m]
            if r["withheld"]:
                sites = r["withheld"].replace("|", ", ")
                print(f"    {label}   {sites}")
                print(f"      {r['within_sign']}   {change(r).replace('%', ' pp')}")
            else:
                print(f"    {label}   no position affected")
        print()
    print("Each range allows unknown calls on both versions to vary freely.")
    print(
        "It describes sensitivity to those positions. It is not a confidence interval."
    )
    print("The edited sequences have no matched measurements here.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "view",
        choices=("status", "example", "hybrid", "network", "fragment"),
        nargs="?",
        default="status",
    )
    ap.add_argument("item", nargs="?")
    ap.add_argument("--span", nargs=2, type=int, metavar=("LEFT", "RIGHT"))
    args = ap.parse_args()
    if (args.view in ("network", "fragment")) != bool(args.item) or (
        args.span and args.view != "fragment"
    ):
        ap.error(
            "Use a window for network, or an integer ID and optional --span for fragment"
        )
    try:
        if args.view == "network":
            network(args.item)
        elif args.view == "fragment":
            show(int(args.item), tuple(args.span) if args.span else None)
        else:
            {"status": status, "example": example, "hybrid": hybrid}[args.view]()
    except ValueError as e:
        ap.error(str(e))
