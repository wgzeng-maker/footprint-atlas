"""Archive review and direct recount using only the Python standard library."""

from collections import Counter
import csv
from functools import lru_cache
from itertools import product
from math import isclose
from pathlib import Path
from association.terminal import inputs
from footprint_atlas import triple_view as view
from footprint_atlas.triple_groups import missing, shelves

OUT = Path(__file__).resolve().with_name("results")
CASES = ("W22-C937G", "W22-G850C", "W22-G942C", "W00-C620G", "W13-G913T", "R02-G1404T")


@lru_cache(maxsize=None)
def read(stem):
    with (OUT / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def one(stem, **opts):
    (r,) = [r for r in read(stem) if all(r[k] == str(v) for k, v in opts.items())]
    return r


def split(r, k, cast=int):
    return list(map(cast, r[k].split("|"))) if r[k] else []


def recount(t):
    """Independently count all six saved 64-row tables and the 27 recorded patterns."""
    v, q = inputs()
    w, tag = t["edit"].split("-", 1)
    pos = split(t, "sites")

    def batch(label):
        u = v[w][label]
        a, b, c = [u[p] for p in pos]
        result = []
        for j in (0, 64, 128):
            cells = Counter(
                4 * ((a >> k) & 1) + 2 * ((b >> k) & 1) + ((c >> k) & 1)
                for k in range(j, j + 64)
            )
            result.append([cells[z] for z in range(8)])
        return result

    orig = batch("WT")
    edit = batch(tag)
    for label, m in (("original", orig), ("edited", edit)):
        if sum(m, []) != split(t, label):
            raise ValueError("Simulation table mismatch at " + t["edit"])
    # Recorded bytes are 0 for missing, 1 accessible, 2 protected.
    counts = Counter(zip(*(q[w][p] for p in pos), strict=True))
    grid = [counts[k] for k in product((1, 2, 0), repeat=3)]
    complete = sum(counts[k] for k in product((1, 2), repeat=3))
    if int(t["complete"]) != complete or int(t["measured"]) != sum(grid):
        raise ValueError("Original coverage mismatch")
    return dict(
        sites=pos,
        original=orig,
        edited=edit,
        rank=split(t, "rank", float),
        raw=split(t, "raw", float),
        delta=split(t, "delta", float),
        direction=int(t["direction"]),
        repeat=t["repeat"] == "True",
        bound=float(t["bound"]),
        minimum=float(t["minimum"]),
        support=split(t, "support"),
        tails=split(t, "tails", float),
        groups_before=shelves(view.together(orig)),
        groups_after=shelves(view.together(edit)),
        observed=dict(n=sum(grid), complete=complete, table=grid, groups=missing(grid)),
    )


def panel(t):
    return dict(
        window=t["window"],
        edit=t["edit"],
        band=t["band"],
        base=int(t["base"]),
        triples=int(t["triples"]),
        tied=int(t["tied"]),
        example=recount(t) if int(t["selected"]) else None,
    )


def gains():
    f = dict(panel="W", view="all", base="pairs", add="score")
    return one("summary", **f), one("trees", **f)


def filtered(filters, window=None):
    """Filter archived primary nominations in their saved order, never by held p."""
    records = [r for r in read("links") if r["band"] == "spaced"]
    if window is not None:
        records = [r for r in records if r["window"] == window.upper()]
        if not records:
            raise ValueError("--filter accepts an optional window such as W22")
    for r in records:
        fixed = 1 in split(r, "support")
        reachable = bool(int(r["minimum_pass"]))
        repeat = r["repeat"] == "True"
        state = "fixed" if fixed else "room" if reachable else "limited"
        flags = {"all", state, "repeated" if repeat else "unrepeated"}
        if int(r["complete"]) < 20:
            flags.add("weak")
        if flags.issuperset(filters):
            yield r, state


def listing(filters, window=None, limit=10):
    if limit < 1:
        raise ValueError("Choose a positive --limit")
    matches = list(filtered(filters, window))
    print(
        f"SIMULATED EDITS    Spaced sites    {len(matches)} matches    Showing {min(limit, len(matches))}"
    )
    if not matches:
        return
    print("Edit          Sites                Original   Choices  Repeat  Resolution")
    for r, state in matches[:limit]:
        xyz = "/".join(map(str, split(r, "sites")))
        choices = r["support"].replace("|", " / ")
        original = r["complete"] + "/" + r["measured"]
        repeat = "yes" if r["repeat"] == "True" else "no"
        print(
            f"{r['edit']:<13} {xyz:<18} {original:>9} {choices:>9}  {repeat:<7} {state}"
        )
    print("Original = measured reads with all three calls / total.")
    print("Choices = possible counts in each check with pairs and pooled counts fixed.")
    print(
        "Fixed = one answer in a check. Limited = several, none can pass both checks."
    )
    print(
        "Room = both cutoffs attainable. No edit passed. Repeat refers to signs only."
    )
    print("Inspect  python3 -S review.py triples " + matches[0][0]["edit"])
    if len(matches) > limit:
        print(f"Add --limit {len(matches)} to see all matches.")


def overview():
    print("DO THREE POSITIONS HELP?")
    print("\nOriginal mouse DNA    100 windows with measured molecules")
    print("The three-site score adds a small gain after calibration.")
    print("                               Error before    With score    Improved")
    for label, m in zip(
        ("Linear comparison", "Flexible comparison"), gains(), strict=True
    ):
        print(
            f" {label:<27} {float(m['baseline']):10.6f}    {float(m['augmented']):10.6f}      {m['improved']}/{m['n']}"
        )
    r = one("summary", panel="W", view="all", base="pairs", add="raw")
    print(
        f" Using raw model probabilities increased error by {-float(r['relative']):.1%}."
    )
    m = one("nominations", panel="all", band="spaced")
    n = sum(int(t["triples"]) for t in read("nominations") if t["panel"] == "all")
    print(f"\nEdited DNA    {n:,} combinations of edits and three positions")
    print(
        f" One spaced choice per edit. {m['repeat']} of {m['edits']} repeated the sign twice."
    )
    print(
        f" {m['passed']} passed the individual test. Only {m['attainable']} could possibly pass."
    )
    fixed = [
        t for t in read("links") if t["band"] == "spaced" and 1 in split(t, "support")
    ]
    repeated = sum(t["repeat"] == "True" for t in fixed)
    print(
        f" {len(fixed)} had only one possible answer in at least one check, including {repeated} repeaters."
    )
    print(" Here we hold all pairs and the combined three-site counts fixed.")
    e = one("sensitivity", source="reserve", subset="repeated")
    print(
        f" Extra draws were available for {e['n']} repeaters. {e['repeat']} repeated twice again."
    )
    gain = one(
        "changes", panel="W", band="spaced", view="sets", base="pairs", add="full"
    )
    print(
        f" On W, adding the score lowered signed forecast error by {float(gain['relative']):.3%}."
    )
    print(" These changes are predictions. There are no measured edited molecules.")
    print("\nTry  python3 -S review.py triples W22-C937G --response right")
    print("Or   python3 -S review.py triples --filter room --filter repeated")
    print("Or   python3 -S review.py quartets W22-G850C")


def show(edit=None, joint=None, response=None):
    if edit is None:
        if joint is not None or response:
            raise ValueError("Use a single edit when choosing a response or count")
        overview()
        return
    rows = [panel(t) for t in read("links") if t["edit"] == edit]
    if len(rows) != 2:
        raise ValueError("Use a single edit such as W22-C937G")
    doc = dict(
        format=view.FORMAT,
        source="archive",
        tests=742,
        manual=False,
        separation=50,
        panels=rows,
    )
    view.display(doc, edit=edit, joint=joint, response=response or "middle")
    extra = [
        t for t in read("reserve") if t["edit"] == edit and t["source"] == "reserve"
    ]
    if extra:
        (e,) = extra
        print("\nAdditional draws for the fixed spaced choice")
        print("  Rows per version", e["rows"])
        print(
            "  Matched the first sign in both halves",
            "yes" if int(e["repeat"]) else "no",
        )
        print("  Passed both tests", "yes" if int(e["passed"]) else "no")


def check_summary():
    for detail, summary in (
        ("windows", "summary"),
        ("tree_windows", "trees"),
        ("change_windows", "changes"),
    ):
        for s in read(summary):
            values = [
                v
                for v in read(detail)
                if v["window"][0] == s["panel"]
                and v["view"] == s["view"]
                and v.get("band") == s.get("band")
                and (detail != "change_windows" or int(v["total"]))
            ]
            if len(values) != int(s["n"]):
                raise ValueError("Incorrect denominator")

            def difference(v):
                return (
                    float(v["direction"]) - 0.5
                    if s["base"] == "half"
                    else float(v[s["base"]]) - float(v[s["add"]])
                )

            diffs = list(map(difference, values))
            if not isclose(sum(diffs) / len(diffs), float(s["gain"]), abs_tol=3e-10):
                raise ValueError("Mean difference mismatch")
            low = s["omit_min"]
            if low and not isclose(
                (sum(diffs) - max(diffs)) / (len(diffs) - 1), float(low), abs_tol=3e-10
            ):
                raise ValueError("Leave-one-out difference mismatch")
