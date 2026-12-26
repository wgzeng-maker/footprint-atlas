"""Terminal evidence and an independent integer recount of any recorded pair."""

import csv
import gzip
from pathlib import Path
from itertools import combinations, permutations
from functools import lru_cache

from footprint_atlas import association_view as view
from hidden.audit import unpack
from hidden.terminal import histogram

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "association" / "results"


def read(stem, **where):
    with (DIRECTORY / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == v for k, v in where.items())
        ]


def one(stem, **where):
    (record,) = read(stem, **where)
    return record


@lru_cache(maxsize=1)
def inputs():
    measured = {}
    with gzip.open(
        ROOT / "footprint_atlas" / "mouse.csv.gz", "rt", encoding="ascii"
    ) as f:
        for r in csv.DictReader(f):
            sites = list(map(int, r["sites"].split("|")))
            raw = bytes.fromhex(r["calls"])
            measured[r["window"]] = {
                p: raw[i :: len(sites)] for i, p in enumerate(sites)
            }
    return unpack(), measured


@lru_cache(maxsize=1)
def cuts():
    # Use ordered indices directly instead of the vectorized block products.
    groups = list(combinations(range(4, 12), 4))
    return [list(permutations(g)) for g in [(0, 1, 2, 3), *groups]]


def recount(edit, left, right, rank=0):
    data, measured = inputs()
    name, version = edit.split("-", 1)
    if name not in data or version not in data[name] or version == "WT":
        raise ValueError("Unknown edit")
    sites = data[name]["WT"]
    if (
        left not in sites
        or right not in sites
        or left >= right
        or any(
            abs(p - int(s[1:-1])) <= 5
            for s in version.split("+")
            for p in (left, right)
        )
    ):
        raise ValueError(
            "Use two distinct retained positions outside the five-base guard"
        )
    w, a = (
        [histogram(data[name][tag], left, right, j, j + 16) for j in range(0, 192, 16)]
        for tag in ("WT", version)
    )

    def section(orders):
        d = h = 0
        for i, j, k, m in orders:
            tw = w[i][0] * w[j][3]
            uw = w[i][1] * w[j][2]
            ta = a[k][0] * a[m][3]
            ua = a[k][1] * a[m][2]
            d += ta * uw - ua * tw
            h += (ta + ua) * (tw + uw)
        return d, h

    early, *later = [section(order) for order in cuts()]
    s = later[0]
    t = later[-1]
    sq = linear = weight = 0
    for (u, v), (p, q) in zip(later[:35], reversed(later[35:]), strict=True):
        sq += u * p
        linear += u * q + v * p
        weight += v * q
    cells = [0] * 9
    original = measured[name]
    for x, y in zip(original[left], original[right], strict=True):
        k = (x - 1) * 2 + y - 1 if x and y else 3 + x if x else 5 + y if y else 8
        cells[k] += 1
    return [left, right, rank, *early, *s, *t, sq, linear, weight, *cells]


def overview():
    signal = one("outcome", view="primary", name="signal", against="zero")
    gain = one("outcome", view="primary", name="direct", against="zero")
    choice = one("leaders", role="primary")
    cost = one("screen", method="sites")
    contrast = one("matched", panel="central", scope="clean", guard="5", recorded="0")
    influence = one("concentration", view="central_5", test="lead_outside")
    print("WHICH PREDICTED LINKS HOLD UP?")
    print(
        f"  {signal['edits']} single substitutions in {signal['windows']} mouse regions. Predictions only."
    )
    print("  Compare two molecules that differ at both sites.")
    print("  Do their two protected marks fall together or on separate molecules?")
    print()
    print(
        f"  Pick the strongest early contrast per edit   {100 * float(choice['pilot']):.1f} points"
    )
    print(
        f"  Check the same pairs on later draws          {100 * float(choice['retained']):.1f} points in the earlier direction"
    )
    print("  Values above are weighted changes in percentage points.")
    print(
        f"  The raw pilot forecast beat assuming no change in {gain['wins']} of {gain['windows']} regions."
    )
    print()
    print(
        f"  Picking one edit per region by site changes kept {float(cost['share']):.0%} of estimated signal."
    )
    print(
        f"  Among {contrast['windows']} CTCF regions, motif edits had larger estimated changes in {contrast['wins']}."
    )
    print(
        f"  Five regions accounted for {float(influence['net5']):.0%} of the net difference."
    )
    print(
        "  Use a short list for review. This cannot identify a protein or verify an edit."
    )
    print()
    print("  python3 -S review.py association W13-G913T")
    print("  python3 -S review.py association W13-G913T --pair 604 1261")


def record(r):
    vals = {
        k: int(r[k])
        for k in (
            "positions",
            "retained",
            "pairs",
            "in_scope",
            "later_complete",
            "supported",
            "recorded",
            "measured_original",
        )
    }
    return dict(
        window=r["window"],
        edit=r["edit"],
        mixed_pilot=r["window"] in ("R00", "R01"),
        grid_changed=False,
        common_change=False,
        comparison=r["comparison"],
        squared_points=float(r["squared_points"]) if r["squared_points"] else None,
        probes=[],
        **vals,
    )


def show(key, coords=None):
    if not key:
        overview()
        return
    rows = [record(r) for r in read("panel") if key in (r["window"], r["edit"])]
    if not rows:
        raise ValueError("Use a window or edit, e.g. W13 or W13-G913T")
    pair = None
    if coords:
        if len(rows) != 1 or rows[0]["edit"] != key:
            raise ValueError("Use an edit ID with --pair")
        pair = view.detail(recount(key, *sorted(coords)))
    elif len(rows) == 1:
        rows[0]["probes"] = [
            view.detail([int(r[k]) for k in view.FIELDS])
            for r in read("highlights", edit=key)
        ]
    doc = dict(
        records=rows, options=dict(guard=5, separation=50, common=False, shared=False)
    )
    view.display(doc, picked=pair, window=key if "-" not in key else None)
