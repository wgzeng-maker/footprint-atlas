"""Display a change of predicted association using only the standard library."""

from . import cooccurrence

# Integer representation of the four-block contrasts and the three sums
# over all 35 cuts of the later predictions. -1 in a nonnegative weight
# means missing. Complete cases with zero weight have no support.
FIELDS = (
    "left",
    "right",
    "rank",
    "pilot_d",
    "pilot_h",
    "b_d",
    "b_h",
    "c_d",
    "c_h",
    "squared_sum",
    "linear_sum",
    "weight_sum",
    *("recorded_" + k for k in cooccurrence.COMPLETE + cooccurrence.PARTIAL),
)
MEASURED = FIELDS.index("recorded_00")


def ratio(d, h):
    return float(d / h) if h > 0 else None


def detail(row):
    info = dict(left=int(row[0]), right=int(row[1]), rank=int(row[2]))
    for key, col in (("pilot", 3), ("second", 5), ("third", 7)):
        info[key] = ratio(row[col], row[col + 1])
        info[key + "_status"] = (
            "missing"
            if row[col + 1] < 0
            else ("supported" if row[col + 1] else "uninformative")
        )
    a, b, c = info["pilot"], info["second"], info["third"]
    if None in (a, b, c) or row[11] <= 0:
        direction = "unresolved"
    elif a == 0:
        direction = "no pilot direction"
    elif a * b > 0 and a * c > 0:
        direction = "both follow"
    elif a * b < 0 and a * c < 0:
        direction = "both reverse"
    elif b == 0 or c == 0:
        direction = "includes a tie"
    else:
        direction = "disagree"
    info.update(
        direction=direction,
        later=ratio(row[10], 2 * row[11]),
        original_total=None,
        original_called=None,
        original_status="unavailable",
        observed=None,
        low=None,
        high=None,
        guaranteed=None,
    )
    raw = row[MEASURED:]
    if raw[0] >= 0:
        cells = list(map(int, raw))
        record = cooccurrence.payload(cells)
        complete = sum(cells[:4])
        info.update(
            original_total=sum(cells),
            original_called=complete,
            observed=record["q"],
            low=record["low"],
            high=record["high"],
            guaranteed=record["guaranteed"],
            original_status="uninformative"
            if record["q"] is None
            else ("sparse" if complete < 20 else "scored"),
        )
    return info


def display_link(row):
    def pp(k):
        return "   -- " if row[k] is None else f"{100 * row[k]:+6.1f}"

    calls = "no reads"
    if row["original_total"] is not None:
        calls = (
            f"{row['original_called']}/{row['original_total']} "
            + row["original_status"]
        )
    print(
        f"{row['left']:>5} {row['right']:>5}   {pp('pilot')} {pp('second')} {pp('third')}  {pp('later')}    {row['direction']:<19} {calls}"
    )
    if row["low"] is not None:
        value = "unknown" if row["observed"] is None else f"{row['observed']:.1%}"
        caveat = "" if row["guaranteed"] else " if defined"
        print(
            f"              Original pairing {value}    Missing-call range {row['low']:.1%} to {row['high']:.1%}{caveat}"
        )


def display(doc, one=None, picked=None, window=None):
    opts = doc["options"]
    rows = [
        r
        for r in doc["records"]
        if (not one or r["edit"] == one) and (not window or r["window"] == window)
    ]
    if not rows:
        raise ValueError("Unknown edit or window")
    print("PAIRING OF PROTECTED MARKS   Predictions")
    print(
        "Compare two molecules that differ at both sites. How often are both protected marks on one molecule?"
    )
    print(
        f"Guard {opts['guard']} bp   Summary separation >= {opts['separation']} bp   "
        + ("Common sites" if opts["common"] else "Per-edit sites")
    )
    print(
        "Assumes ordered, independent blocks of 16 draws. No validation on edited DNA."
    )
    if any(r["mixed_pilot"] for r in rows):
        print(
            "Caution   Some early predictions in R00 and R01 used a different numerical implementation."
        )
    if any(r["grid_changed"] or r["common_change"] for r in rows):
        print(
            "Assay grids changed. "
            + (
                "Only overlapping positions compared."
                if opts["shared"]
                else "Affected comparisons blocked."
            )
        )
    print(
        f"{len(rows):,} {'edit' if len(rows) == 1 else 'edits'}   {sum(r['pairs'] for r in rows):,} pairs   {sum(r['supported'] for r in rows):,} supported in scope"
    )
    if len(rows) == 1:
        rec = rows[0]
        print(
            f"{rec['edit']}   {rec['comparison']}   {rec['retained']} of {rec['positions']} positions retained"
        )
        n = rec["in_scope"]
        print(
            f"{n} pairs in scope   {rec['later_complete']} complete in later draws   {rec['supported']} informative"
        )
        if rec["measured_original"]:
            print(
                f"{rec['recorded']} pairs have 20+ measured original reads and at least one informative comparison."
            )
        score = rec["squared_points"]
        if score is not None:
            print(
                f"Weighted squared change across later batches   {score:.3f} squared percentage points"
            )
            if score < 0:
                print(
                    "A negative estimate can arise from sampling noise. Magnitude unresolved."
                )
        links = [picked] if picked is not None else rec["probes"]
        if links:
            if (
                picked is not None
                and picked["right"] - picked["left"] < opts["separation"]
            ):
                print("This pair falls below the distance used for the summary.")
            print(
                "Requested pair"
                if picked is not None
                else "Pilot highlights   Ranked once. No shared endpoints."
            )
            print(
                " Left Right    Pilot    B      C    Later     Direction vs pilot  Original calls"
            )
            for e in links:
                display_link(e)
            print(
                "Shifts in percentage points. B and C use 64 later draws each. Later pools 35 splits of the same data."
            )
        else:
            print("No pilot highlights. Inspect the status and retained positions.")
        print(
            "A repeated direction is descriptive. It does not identify a protein or prove an interaction."
        )
    else:
        if window or len(rows) <= 12:
            print(
                "Edit                     Retained     Pairs    Later support   Estimate    Status"
            )
            for r in rows:
                val = (
                    "--"
                    if r["squared_points"] is None
                    else f"{r['squared_points']:.3f}"
                )
                print(
                    f"{r['edit']:<25} {r['retained']:5} {r['pairs']:10} {r['supported']:12}  {val:>10}    {r['comparison']}"
                )
            print(
                "Estimates are squared percentage points. Negative estimates can arise from sampling noise."
            )
        print(f"Use --edit {rows[0]['edit']} to inspect one comparison.")
