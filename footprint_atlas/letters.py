"""Offline representation of all paired outcomes at a variable nucleotide.

The data include marginal counts and joint intersections, not read identifiers.
Unobserved calls never become protected calls. No numerical stack is needed
to display, export or read a selected pair.
"""

import base64
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
import zlib

from . import store, rank_grid
from .pair_evidence import ranges

FORMAT = "footprint-atlas/letters/1"
LABELS = {
    "deferred": "Deferred by the budget",
    "unresolved": "Incomplete pilot",
    "single": "Only one substitution",
    "changed": "Different measurement grids",
    "few_sites": "Fewer than two shared sites",
    "few_rows": "Insufficient rows",
    "unknown": "Difference unresolved",
    "weak": "Below the cutoff",
    "failed": "Did not repeat",
    "repeated": "Repeated in both checks",
    "observed": "Measured difference",
}
KEYS = ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx")


def pack(n, ones, missing, joint, width):
    """Little-endian unsigned counts by upper triangle, ordered i then j."""
    if not 0 < n < 2**32 or width not in (1, 2, 4) or n >= 1 << (8 * width):
        raise ValueError("Unsupported count width")
    fields = 4 if any(missing) else 1
    if len(joint) != width * fields * len(ones) * (len(ones) - 1) // 2 or len(
        missing
    ) != len(ones):
        raise ValueError("Unexpected number of cells")
    return dict(
        n=int(n),
        ones=list(map(int, ones)),
        missing=list(map(int, missing)),
        width=width,
        cells=base64.b64encode(zlib.compress(joint, 6)).decode("ascii"),
    )


@lru_cache(maxsize=24)
def expand(text, size):
    decoder = zlib.decompressobj()
    try:
        data = decoder.decompress(base64.b64decode(text, validate=True), size + 1)
    except zlib.error as e:
        raise ValueError("Invalid pair data") from e
    if len(data) != size or not decoder.eof or decoder.unused_data:
        raise ValueError("Incorrect length of count data")
    return data


def table(frame, i, j):
    """Return the nine cells, including any missing observations, from two column indices."""
    m = len(frame["ones"])
    if not 0 <= i < j < m:
        raise ValueError("Use two distinct retained positions in increasing order")
    width, n = frame["width"], frame["n"]
    fields = 4 if any(frame["missing"]) else 1
    stride = fields * width
    raw = expand(frame["cells"], stride * m * (m - 1) // 2)
    offset = stride * (i * (2 * m - i - 1) // 2 + j - i - 1)
    values = [
        int.from_bytes(raw[k : k + width], "little")
        for k in range(offset, offset + stride, width)
    ]
    x, y = (frame["ones"][k] for k in (i, j))
    left_x, right_x = (frame["missing"][k] for k in (i, j))
    if fields == 1:
        d = values[0]
        a, b, c = n - x - y + d, y - d, x - d
    else:
        a, b, c, d = values
    z = (
        a,
        b,
        c,
        d,
        n - x - left_x - a - b,
        x - c - d,
        n - y - right_x - a - c,
        y - b - d,
    )
    out = (*z, n - sum(z))
    if min(out) < 0 or max(out) > n:
        raise ValueError("Inconsistent site and pair counts")
    return out


def locate(row, pair):
    a, b = pair
    places = row["sites"]
    if a >= b or a not in places or b not in places:
        raise ValueError(
            "Choose two increasing retained sites. Check exclusions on this position."
        )
    return places.index(a), places.index(b)


def agreement(h):
    n = sum(h)
    if not n:
        raise ValueError("Agreement requires a nonempty table")
    return F(h[0] + h[3], n), 1 - F(h[1] + h[2], n)


def separate(h):
    """Sharp extremes with each site's totals and no information on co-occurrence."""
    n = sum(h)
    if len(h) == 4:
        h = (*h, 0, 0, 0, 0, 0)
    a, b, c, d, e, f, g, k, _ = h
    x, X = c + d + f, n - a - b - e
    y, Y = b + d + k, n - a - c - g
    return F(max(0, x + y - n, n - X - Y), n), 1 - F(max(0, x - Y, y - X), n)


def difference(first, other, metric=agreement):
    a, b = metric(first)
    c, d = metric(other)
    return c - b, d - a


def delta_text(band):
    lo, hi = band
    text = f"{float(lo) * 100:+.2f}"
    if lo != hi:
        text += f" to {float(hi) * 100:+.2f}"
    return text + " points"


def additional(row):
    more = row.get("reserve")
    if not more or not more["n"]:
        return None
    return [
        tuple(x + y for x, y in zip(a, b, strict=True))
        for a, b in zip(*more["halves"], strict=True)
    ]


def show_more(row):
    more = row.get("reserve")
    if not more:
        return
    print("\nAdditional saved predictions at this pair")
    names = more["versions"]
    if not more["n"]:
        missing = [
            k for k, n in zip(names[1:], more["available"][1:], strict=True) if not n
        ]
        print("  Cannot check both substitutions. Missing " + ", ".join(missing))
        return
    total = additional(row)
    for t, h in zip(names, total, strict=True):
        print(
            f"  {t:<12}{h[0] + h[3]:>5} of {sum(h)} agree    {format_range(agreement(h))}"
        )
    print(f"  {names[2]} minus {names[1]}    {delta_text(difference(*total[1:]))}")
    print(
        "  If only separate site counts were kept    "
        + delta_text(difference(*total[1:], metric=separate))
    )
    print(
        "  Same comparison by half    "
        + " and ".join(delta_text(difference(*h[1:])) for h in more["halves"])
    )
    print("  Extra draws were saved selectively. No edited DNA was measured.")


def format_range(band):
    if not band:
        return "unresolved"
    x, y = band
    return (
        f"{float(x) * 100:.2f}%"
        if x == y
        else f"{float(x) * 100:.2f}–{float(y) * 100:.2f}%"
    )


def select(doc, window, site):
    subset = [r for r in doc["rows"] if window is None or r["window"] == window]
    if not subset:
        raise ValueError("No matching single-substitution positions")
    if site is None:
        return subset
    if window is None:
        raise ValueError("Select a window before choosing an edited base")
    for r in subset:
        if r["site"] == site:
            return r
    raise ValueError("No single substitution at this position")


def show(doc, window=None, site=None, pair=None):
    if pair is not None and site is None:
        raise ValueError("Use --pair with an edited base and window")
    if doc.get("format") != FORMAT:
        raise ValueError("Unknown letter comparison")
    rows = select(doc, window, site)
    measured = doc["source"] == "measured"
    print(
        ("Measured calls" if measured else "Model predictions") + f"    {doc['label']}"
    )
    if site is None:
        by = Counter(r["status"] for r in rows)
        print(
            f"{len(rows):,} edited bases    {sum(len(r['versions']) - 1 for r in rows):,} substitutions    {sum(r['pairs'] for r in rows):,} within-base pairs scanned"
        )
        for k, label in LABELS.items():
            if by[k]:
                print(f"  {label:<36} {by[k]:>6,}")
        focus = [r for r in rows if window or r["status"] in ("repeated", "observed")]
        for r in focus:
            which = ", ".join(r["versions"][1:])
            lead = " / ".join(map(str, r.get("lead", [])))
            print(
                f"  {r['window']:<6} {r['site']:>5}   {which:<26} {lead:<13} {LABELS[r['status']]}"
            )
        print(f"Cutoff    {doc['points']} percentage points between two substitutions.")
        if not measured:
            print(
                "Only the first batch selects a pair. The next two check the same direction."
            )
        print(
            "Agreement counts both accessible and both protected. It cannot identify a protein."
        )
        return
    row = rows
    print(f"{window}    Edited base {site}    " + "   ".join(row["versions"]))
    print(
        f"{len(row['sites'])} retained sites    {len(row['excluded'])} excluded    {row['pairs']:,} pairs scanned"
    )
    if not row.get("blocks"):
        if pair is not None:
            raise ValueError("This position has no pair comparison")
        print(LABELS[row["status"]])
        return
    manual = pair is not None
    targets = pair if manual else row["lead"]
    i, j = locate(row, targets)
    print(
        f"Positions {targets[0]} and {targets[1]}    "
        + ("Manual inspection" if manual else LABELS[row["status"]])
    )
    if not manual:
        print("Compared substitutions    " + " versus ".join(row["contrast"]))
    if row["changed"]:
        print("Different measurement grids. Only shared positions are compared.")
    a, b = [row["versions"].index(t) for t in row["contrast"]]
    if set(row["blocks"]) != set(doc["batches"]):
        raise ValueError("Unknown batch")
    print("Agreement means both accessible or both protected on the same molecule.")
    for name in doc["batches"]:
        ledger = [table(frame, i, j) for frame in row["blocks"][name]]
        print(
            f"\n{name.capitalize()}    00 / 01 / 10 / 11    0 accessible, 1 protected"
        )
        for tag, h in zip(row["versions"], ledger, strict=True):
            cells = " / ".join(map(str, h[:4]))
            print(
                f"  {tag:<12}{cells:<22} {sum(h[4:]):>4} incomplete    Agree {format_range(agreement(h))}"
            )
            print(
                f"    Right protected among left-protected    {format_range(ranges(h)[1][1])}"
            )
        print(
            f"  {row['versions'][b]} minus {row['versions'][a]}    {delta_text(difference(ledger[a], ledger[b]))}"
        )
        print(
            "  With only separate counts    "
            + delta_text(difference(ledger[a], ledger[b], separate))
        )
        fit = rank_grid.fit(ledger)
        if fit is not None and len(ledger) == 4:
            print(
                f"  Extra error from all versions together    {float(fit.extra) * 100:.3f} points"
            )
        elif fit is None:
            print("  Joint rank test unresolved with incomplete calls")
    if list(targets) == row["lead"]:
        show_more(row)
    ref = doc["reference"].get(window)
    if ref:
        h = table(
            ref["frame"], ref["sites"].index(targets[0]), ref["sites"].index(targets[1])
        )
        print(
            f"\nMeasured original    {sum(h[:4])} of {sum(h)} readable at both    Agreement {format_range(agreement(h))}"
        )
    print("Differences describe separate samples. No binding order is inferred.")


def load(folder):
    store.verify(folder)
    with gzip.open(folder / "letters.json.gz", "rt", encoding="utf-8") as f:
        doc = json.load(f)
    if doc.get("format") != FORMAT:
        raise ValueError("Unknown letter comparison")
    return doc
