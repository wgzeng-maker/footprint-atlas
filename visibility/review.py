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
    print("Four-site test on those same fragments")
    print("  We found no clear gain from predicting changes in how sites")
    print("  occur together, beyond changes in individual frequencies.\n")
    print("SMFNet predictions")
    print("  The original screen chose edits that preserve the readable positions.")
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
    print("           python3 -S visibility/review.py design")
    print("           python3 -S visibility/review.py pilot")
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


def selection():
    rows = list(read_csv(OUTPUT / "design.csv"))
    included = [r for r in rows if r["included"] == "1"]
    gains = [r for r in rows if r["gained"] and not r["lost"]]
    lost = [r for r in rows if r["lost"]]
    interrupted = [r for r in lost if int(r["interrupted_rows"])]
    long = [r for r in lost if int(r["joined_breaks"])]
    positions = {(r["window"], r["version"][1:-1]) for r in interrupted}
    print("WHICH SINGLE CHANGES DID WE SIMULATE?   |   First ten regions only\n")
    print(f"  {len(rows):>3}   single changes considered")
    print(f"  {len(included):>3}   kept because all readable positions stayed the same")
    print(f"  {len(rows) - len(included):>3}   excluded before prediction\n")
    print("Among those excluded")
    print(f"  {len(gains):>3}   would add positions without losing any")
    print(f"  {len(lost):>3}   would lose a position, sometimes gaining one too\n")
    print("If we applied the shared-position filter to the original reads,")
    print(
        f"{len(interrupted)} substitutions at {len(positions)} bases could hide an accessible mark"
    )
    print("between two protected neighbors on at least one molecule.")
    print(f"Only {len(long)} would hide a break between two long stretches.")
    print("All six depend on the same mark at 721 on R00 read 83.\n")
    print("We have no edited molecules for the excluded changes.")
    print("The calculation holds the original measurements fixed.")


def pilot():
    result = one("pilot.csv", against="match_site_means")
    chance = one("pilot.csv", against="chance")
    print("DO JOINT PREDICTIONS HELP?   |   Four sites on real mouse fragments\n")
    print("Take one B6 and one CAST fragment from the same region and library.")
    print("Can their four-site patterns tell us which fragment came from which")
    print("DNA version? Compare SMFNet against a prediction that changes each")
    print("site's frequency while preserving the original associations.\n")
    print(f"  Higher score on {result['positive']} of {result['regions']} regions")
    print(f"  Mean score gain     {float(result['gain']):+.6f} nats per pair")
    print(
        f"  95% bootstrap range {float(result['lower']):+.6f} to {float(result['upper']):+.6f}\n"
    )
    print("Zero is inside that range. The added value is uncertain.")
    print("Even the comparison against random assignment differs by library.")
    print(
        f"  CII {float(chance['CII']):+.6f}    CI {float(chance['CI']):+.6f} nats per pair\n"
    )
    print("This uses saved four-site predictions on natural DNA versions.")
    print("The simulated single edits and long footprints remain untested here.")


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
        choices=(
            "status",
            "example",
            "design",
            "pilot",
            "hybrid",
            "network",
            "fragment",
        ),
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
            {
                "status": status,
                "example": example,
                "design": selection,
                "pilot": pilot,
                "hybrid": hybrid,
            }[args.view]()
    except ValueError as e:
        ap.error(str(e))
