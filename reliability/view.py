"""Read the release in a terminal. Standard library only."""

import argparse
import csv
import gzip
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"


def read(filename):
    path = OUT / filename
    with (
        gzip.open(path, "rt", encoding="utf8", newline="")
        if path.suffix == ".gz"
        else path.open(encoding="utf8", newline="")
    ) as f:
        return list(csv.DictReader(f))


def pct(a, b):
    return f"{100 * int(a) / int(b):.1f}%"


def example():
    sample = next(
        r for r in read("active_boundary_cases.csv.gz") if r["region"] == "chr17:33513079-33515193"
    )
    print(f"MEASURED MOUSE DNA    {sample['region']}    read {sample['row']}")
    print("Positions are relative to the 2,048-base input. Spacing is schematic.\n")
    pos = sample["positions"].split("|")
    center = pos.index(sample["site"])
    full = ["o"] + ["P"] * (center - 1) + ["o"] + ["P"] * (len(pos) - 2 - center) + ["o"]

    def line(title, items):
        print(f"{title:10}" + "".join(f"{t:>5}" for t in items))

    line("Position", pos)
    line("Recorded", full)
    for label, value in (("Omitted", "-"), ("Unknown", "?")):
        display = full.copy()
        display[center] = value
        line(label, display)
    print("""
P protected    o accessible    - omitted position    ? unknown reading

Focus on the two P marks at 702 and 808.

  Recorded     An accessible mark at 755 separates two long stretches.
  Omitted      The caller joins the stretches across a 105-base gap.
  Unknown      Both interpretations fit the remaining readings.

The molecule did not change. We varied what the analysis could see.
Even the original list has a 52-base gap on each side of 755.
""")
    print(
        f"The break at 755 mattered on {sample['n']} separate reads, spanning {sample['pairs']} pairs."
    )
    print("This region was chosen to illustrate repeated dependence on one site.")
    print("The evidence describes marks, without identifying the proteins present.")


def network(window=None):
    print("SIMULATED EDITS    /    Prediction sensitivity\n")
    print("Each branch links one edit to a comparison of two sites.")
    print("The shift is in percentage points among draws with two long labels.")
    print("Site is a vulnerable measurement position. Lost is the smallest")
    print("number of carefully chosen readings there that can erase the sign.\n")
    print("    DNA change           Pair           Shift       Site    Lost")
    last = None
    rows = [r for r in read("edit_links.csv") if window is None or r["window"] == window]
    if not rows:
        raise ValueError("No selected comparisons in that window")
    for r in rows:
        if r["window"] != last:
            print(r["window"])
            last = r["window"]
        pair = f"{r['left']} -- {r['right']}"
        print(
            f"  + {r['version']:<18}   {pair:<13} {float(r['delta']) * 100:>+7.1f}     {r['site']:>6}   {r['minimum']:>4}"
        )
    print("\nDifferent edits can share the same reference draws. Sites are local.")
    print("These 32 selected contrasts failed the original multiple-test check.")
    print("No edited DNA was measured. For details run")
    print("  python3 reliability/view.py edit", rows[0]["window"], rows[0]["version"])


def edit(window, version):
    d = [r for r in read("edit_witness.csv") if r["window"] == window and r["version"] == version]
    if not d:
        raise ValueError("No match. Run view.py network for the 32 selected predictions.")
    r = d[0]
    extra = next(
        t for t in read("edit_links.csv") if t["window"] == window and t["version"] == version
    )
    print(f"MODEL ONLY    {window}    {version}")
    print(f"\nDNA edit {version} ---> share joined at {r['left']} and {r['right']}")
    print("                       |")
    print(f"                       +-- vulnerable readout at {r['site']}\n")
    print("                          Original       Edited")

    def line(label, a, b, c, d):
        x = f"{a}/{b} {pct(a, b)}"
        y = f"{c}/{d} {pct(c, d)}"
        print(f"{label:<24}  {x:>12}   {y:>12}")

    line("Saved model output", r["x"], r["nx"], r["y"], r["ny"])
    line(
        "One possible completion",
        r["wt_filled_joined"],
        r["wt_filled_parent"],
        r["alt_filled_joined"],
        r["alt_filled_parent"],
    )
    print("\nEach percentage uses the draws where both endpoints have long labels.")
    print(f"We hid {r['minimum']} specific marks at position {r['site']} out of 256 model draws.")
    print("The second line uses the opposite values for those hidden marks.")
    for name, key in [("Original", "wt"), ("Edited", "alt")]:
        group = r[key + "_evaluation_rows"]
        if group:
            print(
                textwrap.fill(
                    name + " evaluation rows   " + group.replace("|", ", "),
                    width=74,
                    subsequent_indent="    ",
                )
            )
    print()
    parts = int(r["subsets"])
    possible = int(r["total"])
    if possible < 10**16:
        print(f"Only {parts:,} of {possible:,} subsets of this size can erase the sign.")
    print("Chance under uniform random loss of exactly this many marks at that site")
    print(f"  {100 * float(r['fraction']):.4g}%    Actual gaps may be systematic.")
    print("\nWhen we omitted a whole coordinate instead, the direction held for")
    print(
        f"all {extra['positions']} non-anchor choices in this comparison. Omitting a site changes"
    )
    print("the list used to define a stretch. Keeping it unknown tests the original list.")
    print("Exploratory only. No edited DNA was measured.")
    print("See the read counts with   python3 reliability/view.py loss", window, version)


def loss(window, version):
    matches = [
        r for r in read("loss_links.csv") if r["window"] == window and r["version"] == version
    ]
    if len(matches) != 1:
        raise ValueError("No match. Run view.py network for the selected predictions.")
    r = matches[0]
    print(f"WHERE ARE THE GAPS?   {window}    {version}")
    print(f"Original mouse DNA    {r['region']}")
    print(
        f"Of {r['all_rows']} reads, {r['visible_rows']} had calls at both {r['left']} and {r['right']}."
    )
    print("\nAt one extra position at a time, how often could missing marks")
    print("alone allow a tie or a reversal in the model comparison?\n")
    print("Position   Missing on mouse reads    Minimum lost    Chance under rule")

    def line(p, missing, minimum, risk):
        fraction = f"{missing} / {r['visible_rows']}"
        pct_risk = "<0.01%" if 0 < float(risk) < 0.0001 else f"{100 * float(risk):.2f}%"
        print(
            f"{p:>8}   {fraction:>14} {pct(missing, r['visible_rows']):>7}    {minimum:>12}    {pct_risk:>17}"
        )

    line(r["min_site"], r["min_missing"], r["minimum"], r["min_loss"])
    if r["site_visible"] != r["min_site"]:
        line(r["site_visible"], r["missing"], r["chosen_minimum"], r["max_loss_visible"])
    print("""
First row = fewest carefully chosen model marks needed, earliest tie.
Second row, if different = highest chance under this loss rule.

The middle count is a minimum among 256 simulated readings. For the
last column we hide each of the 256 independently at the mouse rate
shown on the left. All other positions stay visible. A different
assumption changes the answer.""")
    print(f"Using all {r['all_rows']} mouse reads to set the rates gives a maximum of")
    print(
        f"{100 * float(r['max_loss_all']):.3g}% at {r['site_all']}. Neither scenario measures biological error."
    )
    print("We measured only original DNA. The edit is a model prediction.")


def intervals():
    print("SINGLE-MARK BREAKS    /    Observed and possible shares\n")
    print("Group          Rows   Observed breaks   Single     Possible share")
    for tag in ("active", "background"):
        print(tag.upper())
        for r in read(tag + "_whole_read.csv"):
            a, b = int(r["observed_s"]), int(r["observed_m"])
            print(
                f"{r['cohort']:<12} {int(r['rows']):7,}   {a:6,} / {a + b:6,}   {pct(a, a + b):>6}    {float(r['low']) * 100:5.1f} to {float(r['high']) * 100:5.1f}%"
            )
    print("""
Rows count distinct source read IDs. Three means 3+ recorded marks.
Covered85 and covered95 require that percentage of sites recorded.
Witnessed requires an already fully observed, bracketed break.
Observed uses only complete local patterns. The range also permits
additional breaks on the same reads if missing calls were known.
Different row filters select different subsets of molecules.
The ranges describe logical possibilities, without likelihood weights.""")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="task")
    commands.add_parser("example")
    commands.add_parser("ranges")
    n = commands.add_parser("network")
    n.add_argument("--window")
    e = commands.add_parser("edit")
    e.add_argument("window")
    e.add_argument("version")
    scenario = commands.add_parser("loss")
    scenario.add_argument("window")
    scenario.add_argument("version")
    a = cli.parse_args()
    if a.task == "example":
        example()
    elif a.task == "network":
        network(a.window)
    elif a.task == "edit":
        edit(a.window, a.version)
    elif a.task == "loss":
        loss(a.window, a.version)
    elif a.task == "ranges":
        intervals()
    else:
        print((HERE / "brief.txt").read_text(), end="")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        raise SystemExit(str(err))
