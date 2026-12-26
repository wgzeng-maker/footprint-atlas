"""Terminal view of the change within groups. Uses only the standard library."""

from collections import Counter
import gzip
import json

from . import store

FILE = "within.json.gz"
LABEL = "footprint-atlas/within/1"


def state(value):
    return "protected" if value else "accessible"


def percent(value):
    return f"{value:.1%}" if value is not None else "unknown"


def points(value):
    return f"{100 * value:+.2f}" if value is not None else "unknown"


def locate(doc, edit=None, window=None):
    options = [
        r
        for r in doc["edits"]
        if (edit is None or r["edit"] == edit)
        and (window is None or r["window"] == window)
    ]
    if not options:
        raise ValueError(
            "No matching single edit. Use a window or full edit ID from the supplied panel"
        )
    return options


def limits(row):
    x = row["t10"] + row["t11"]
    y = row["t01"] + row["t11"]
    n = row["n"]
    return max(0, x + y - n), min(x, y)


def original_range(cells, group):
    """Sharp empirical range for Y given an X label, allowing every missing call.

    For the lower endpoint, assign any optional row admitting a negative
    response to this group with Y=0. Keep optional known positives out.
    Reverse these choices for the upper endpoint. Bounds are conditional
    on the group being nonempty, which need not be guaranteed.
    """
    if group not in (0, 1) or len(cells) != 9 or min(cells) < 0:
        raise ValueError("Expected an X group and nine nonnegative counts")
    a, b = cells[2 * group : 2 * group + 2]
    left = a + b + cells[4 + group]
    x0, x1, xx = cells[6:]
    maximum = left + x0 + x1 + xx
    low = high = None
    if maximum:
        low = b / (left + x0 + xx) if left + x0 + xx else 1.0
        high = (
            (b + cells[4 + group] + x1 + xx) / (left + x1 + xx)
            if left + x1 + xx
            else 0.0
        )
    return dict(
        measured_n=a + b,
        measured_pos=b,
        measured_low=low,
        measured_high=high,
        measured_min_n=left,
        measured_max_n=maximum,
    )


def implications(n, y, orig_n, orig_pos, edit_n):
    """Compare the fixed original table with *all* edited pairings at these margins."""
    if not (
        n > 0 and 0 <= y <= n and 0 <= orig_pos <= orig_n <= n and 0 <= edit_n <= n
    ):
        raise ValueError("Inconsistent conditional totals")
    if not edit_n:
        return dict(low=None, high=None, direction="unresolved")
    a, b = max(0, y - (n - edit_n)), min(y, edit_n)
    left = a * orig_n - orig_pos * edit_n
    right = b * orig_n - orig_pos * edit_n
    if not orig_n:
        status = "unresolved"
    elif right < 0:
        status = "must decrease"
    elif left > 0:
        status = "must increase"
    elif left == right:
        status = "same only"
    elif right == 0:
        status = "no increase"
    elif left == 0:
        status = "no decrease"
    else:
        status = "either direction"
    return dict(low=a / edit_n, high=b / edit_n, direction=status)


def annotate(r):
    """Keep empirical constraints distinct from statistical evidence."""
    if not r["qualified"]:
        return
    for g in r["groups"]:
        g.update(
            implications(
                r["n"], r["t01"] + r["t11"], g["orig_n"], g["orig_pos"], g["edit_n"]
            )
        )
        if r["original"]:
            g.update(original_range(r["original"]["cells"], g["group"]))


def joint_counts(row, joint):
    if not row["qualified"]:
        raise ValueError("This edit has no selected pair")
    lo, hi = limits(row)
    if not lo <= joint <= hi:
        raise ValueError(
            f"With these two frequencies, --joint must be between {lo} and {hi}"
        )
    n = row["n"]
    x = row["t10"] + row["t11"]
    y = row["t01"] + row["t11"]
    return (n - x - y + joint, y - joint, x - joint, joint)


def describe(r, *, joint=None, archive=False):
    print(f"\n{r['edit']}   /   {r['status']}")
    print(
        f"  {r['sites']} retained positions    {r['qualified']:,} of {r['ordered']:,} ordered pairs eligible in the pilot"
    )
    if not r["qualified"]:
        if joint is not None:
            raise ValueError("No selected pair for --joint")
        print("  No pair passed the pilot rules. The response remains unresolved.")
        return
    print(f"  X = {r['x']} {state(r['x_event'])}    Y = {r['y']} {state(r['y_event'])}")
    print(
        f"  {r['n']:,} evaluation draws per version, separate from the first 64 draws."
    )
    print("  Each row counts Y among molecules in that X group.")
    print(
        "\n  Group at X               Original             Edited       Change in points"
    )
    for g in r["groups"]:
        event = r["x_event"] if g["group"] else 1 - r["x_event"]
        a = f"{g['orig_pos']}/{g['orig_n']} {percent(g['orig'])}"
        b = f"{g['edit_pos']}/{g['edit_n']} {percent(g['changed'])}"
        delta = (
            g["changed"] - g["orig"]
            if g["changed"] is not None and g["orig"] is not None
            else None
        )
        print(f"  {state(event):<13} {a:>19} {b:>19}   {points(delta):>10}")
    print("\n  What changes the overall Y frequency?               Percentage points")
    print(
        f"    Change the group sizes, keep original Y rates      {points(r['composition']):>10}"
    )
    print(
        f"    Allow the rates inside the groups to change        {points(r['within']):>10}"
    )
    print(
        f"    Combined change in Y                               {points(r['dy']):>10}"
    )
    if r["feasible"]:
        print("  The site averages alone allow unchanged rates within groups.")
    else:
        print("  Even the two site averages rule out unchanged rates at these counts.")
    lo, hi = limits(r)
    print(
        f"\n  Edited molecules with both events   {r['t11']}   Possible from averages   {lo} to {hi}"
    )
    print("  With the original pairs known, what do the edited averages allow?")
    for g in r["groups"]:
        if g["low"] is not None:
            label = state(r["x_event"] if g["group"] else 1 - r["x_event"])
            print(
                f"    Y when {r['x']} is {label:<10}    {percent(g['low'])} to {percent(g['high'])}   predicted {percent(g['changed'])}"
            )
            print(f"      Direction at these counts    {g['direction']}")
            if g["odds"] is not None:
                print(
                    f"      Keeping the original odds ratio predicts {percent(g['odds'])}."
                )
    if joint is not None:
        a, b, c, d = joint_counts(r, joint)
        print(
            f"\n  Hypothetical pairing at the same edited averages, both events on {d} draws."
        )
        print(
            f"    Y without X    {b}/{a + b}   {percent(b / (a + b) if a + b else None)}"
        )
        print(
            f"    Y with X       {d}/{c + d}   {percent(d / (c + d) if c + d else None)}"
        )
        print("    The combined change and the group-size contribution are unchanged.")
    support = r.get("original") or {}
    if support:
        print(
            f"\n  Original measurements   {support['complete']} of {support['measured']} have both calls."
        )
        print("  How much can missing calls alone change the measured group rates?")
        for g in r["groups"]:
            label = state(r["x_event"] if g["group"] else 1 - r["x_event"])
            observed = f"{g['measured_pos']}/{g['measured_n']}"
            span = (
                f"{percent(g['measured_low'])} to {percent(g['measured_high'])}"
                if g["measured_max_n"]
                else "unavailable"
            )
            possible = "   group can be empty" if not g["measured_min_n"] else ""
            print(
                f"    Y when {r['x']} is {label:<10}    {observed:>8} complete    {span}{possible}"
            )
        if "gap" in support:
            print(
                f"  Smallest joint discrepancy after filling gaps   {percent(support['gap'])} (sample frequencies)."
            )
        if support["low"] is not None and support["guaranteed"]:
            side = (
                "positive"
                if support["low"] > 0.5
                else "negative"
                if support["high"] < 0.5
                else "unresolved"
            )
            print(f"  Original association with all missing values allowed   {side}.")
        else:
            print("  Too little information to guarantee both sites vary.")
    if "adjusted" in r:
        print(
            f"\n  Adjusted technical p   independent rows {r['adjusted']:.3g}    seed blocks {r['block_adjusted']:.3g}"
        )
        hits = [g for g in r["groups"] if g.get("row_bound")]
        for g in hits:
            label = state(r["x_event"] if g["group"] else 1 - r["x_event"])
            print(
                f"  Estimated minimum drop in Y when X site is {label}   {100 * g['row_bound']:.2f} points under row assumptions."
            )
        if r.get("stable") == 0 and r["status"] == "row candidate":
            print("  Marginal compatibility remains uncertain under sampling.")
        if archive and r["n"] > 128:
            print(
                "  Historical follow-up depth varies by edit. Results are retrospective."
            )


def display(doc, edit=None, window=None, joint=None):
    if joint is not None and not edit:
        raise ValueError("Use --joint with one edit")
    rows = locate(doc, edit, window)
    print(
        "CHANGES WITHIN GROUPS    /    "
        + {
            "archive": "Saved mouse SMFNet predictions",
            "demo": "Constructed software example",
            "input": "User-supplied predictions",
        }[doc["source"]]
    )
    if edit is None:
        counts = Counter(r["status"] for r in rows)
        size = len({r["window"] for r in rows})
        edits = "edit" if len(rows) == 1 else "edits"
        windows = "window" if size == 1 else "windows"
        print(
            f"  {len(rows):,} single {edits} in {size} {windows}. Guard of {doc['guard']} bases."
        )
        print("  " + "    ".join(f"{k}  {v}" for k, v in sorted(counts.items())))
        if window:
            for r in sorted(rows, key=lambda x: (x["base"], x["edit"])):
                line = f"{r['x']} / {r['y']}" if r["qualified"] else "unresolved"
                print(f"    {r['edit']:<22} {line:<18} {r['status']}")
        elif len(rows) > 1:
            picks = [r for r in rows if r["status"] == "row candidate"]
            if picks:
                print(
                    "  Row-based review list    "
                    + "   ".join(t["edit"] for t in picks[:10])
                )
            if doc["source"] == "archive":
                print(
                    "  The edited sequences have no matching experimental measurements."
                )
    if edit is not None or len(rows) == 1:
        describe(rows[0], joint=joint, archive=doc["source"] == "archive")
    print(
        "\nThese are group comparisons across draws. They cannot trace a molecule through time."
    )


def show(base, edit=None, window=None, joint=None):
    store.verify(base)
    with gzip.open(base / FILE, "rt", encoding="utf-8") as f:
        doc = json.load(f)
    if not isinstance(doc, dict) or doc.get("format") != LABEL:
        raise ValueError("Unknown within report format")
    display(doc, edit, window, joint)
