"""Compare the two flanks of a middle call using archived aggregate counts."""

from fractions import Fraction as F
from itertools import combinations, product

from . import letters

NAMES = (("pairs", "Paired calls"), ("sites", "Site percentages"))
LABELS = ("all", "left", "right", "neither")


def divide(a, b):
    return F(a, b) if b else None


def options(n, left, m, r, outer=None):
    """Sharp score and conditional limits with just site totals or the outer table.

    The variable t is the number protected at both outer positions. Matching left
    is possible on at most all left+r-2t disagreements and at least
    max(0, r-t-m, m+left-t-n). The analogous minimum for right gives the upper bound.
    """
    low, high = max(0, left + r - n), min(left, r)
    if n <= 0 or low > high or not 0 <= m <= n:
        raise ValueError("Invalid protected counts")
    if outer is not None:
        if not low <= outer <= high:
            raise ValueError("Incompatible outer counts")
        low = high = outer

    def bounds(t):
        d = left + r - 2 * t
        a = max(0, r - t - m, m + left - t - n)
        b = max(0, left - t - m, m + r - t - n)
        return a, d - b, d

    a, b, d = bounds(low)
    interval = (2 * a - d, 2 * b - d)
    if not d:
        return interval, (None, None), True
    # Each ratio is monotone between the two outer-table extrema. If all
    # outer calls could agree, use the last nonempty table for conditional rates.
    t = min(high, (left + r - 1) // 2)
    c, e, h = bounds(t)
    return (
        interval,
        (min(F(a, d), F(c, h)), max(F(b, d), F(e, h))),
        left + r == 2 * high,
    )


def infer(tables):
    """Recover all four agreement classes. Tables must use identical complete rows."""
    lm, lr, mr = tables
    n = sum(lm)
    if n <= 0 or n != sum(lr) or n != sum(mr) or any(sum(t[4:]) for t in tables):
        raise ValueError("This trio needs complete calls on the same rows")
    left, m, r = lm[2] + lm[3], lm[1] + lm[3], lr[1] + lr[3]
    if (left, m, r) != (lr[2] + lr[3], mr[2] + mr[3], mr[1] + mr[3]):
        raise ValueError("Incompatible site totals")
    x, z, y = [t[0] + t[3] for t in tables]
    common, rem = divmod(x + y + z - n, 2)
    cells = (common, x - common, y - common, z - common)
    if rem or min(cells) < 0:
        raise ValueError("Incompatible pair agreements")
    # Three binary pair tables have one free cell t = count(111).
    u, v, w = (t[3] for t in tables)
    lo = max(0, u + v - left, u + w - m, v + w - r)
    hi = min(u, v, w, n - left - m - r + u + v + w)
    if lo > hi:
        raise ValueError("No possible joint count")
    den = (n - left) * r + left * (n - r)
    return dict(
        n=n,
        cells=cells,
        score=x - y,
        rate=divide(x - common, n - z),
        sites=options(n, left, m, r),
        outer=options(n, left, m, r, v),
        product=F((2 * m - n) * (left - r), n * n),
        rate_product=divide((n - left) * (n - m) * r + left * m * (n - r), n * den),
        joint=(lo, hi),
    )


def group(left, m, r):
    if left == r:
        return 0 if m == left else 3
    return 1 if left == m else 2


def possibilities(code):
    return {
        group(*bits) for bits in product(*[(0, 1) if x == 2 else (x,) for x in code])
    }


CHOICES = tuple(possibilities(v) for v in product(range(3), repeat=3))


def support(hist):
    """Exact bounds for one trio on the original measured rows under arbitrary fills."""
    if len(hist) != 27 or any(type(v) is not int or v < 0 for v in hist):
        raise ValueError("Invalid three-position counts")
    rows = list(zip(hist, CHOICES, strict=True))
    certain = [sum(n for n, q in rows if q == {c}) for c in range(4)]
    a, b = certain[1:3]
    x, y = [sum(n for n, q in rows if c in q) for c in (1, 2)]
    must = sum(n for n, q in rows if q.issubset({1, 2}))
    if not x + y:
        low = high = None
    else:
        low = F(a, a + y) if a + y else F(1)
        high = F(x, x + b) if x + b else F(0)
    return dict(
        n=sum(hist),
        cells=tuple(certain),
        complete=sum(certain),
        rate=divide(a, a + b),
        conditional=(low, high),
        empty=must == 0,
        score=(a - y, x - b),
    )


def identify(w, r, coords):
    key = list(coords)
    if (
        len(key) != 3
        or key != sorted(set(key))
        or not all(x in r["sites"] for x in key)
    ):
        raise ValueError("Choose three increasing retained positions")
    if not r.get("blocks"):
        raise ValueError("This edit was not scanned")
    return [letters.locate(w, p) for p in combinations(key, 2)], [
        letters.locate(r, p) for p in combinations(key, 2)
    ]


def estimates(w, r, coords):
    """Compute all display values from three pairs, retaining the original split."""
    where = identify(w, r, coords)

    def pairs(frame, idx):
        return [letters.table(frame, *p) for p in where[idx]]

    def gather(batches):
        return [
            [pairs(t, k) for k, t in enumerate(part)]
            for part in zip(*batches, strict=True)
        ]

    def add(a, b):
        return [
            tuple(x + y for x, y in zip(s, t, strict=True))
            for s, t in zip(a, b, strict=True)
        ]

    array = gather((w["blocks"], r["blocks"]))
    labels = ["First", "Second"]
    if r.get("extra"):
        before = w["extra"][str(r["extra"][0]["n"])]
        more = gather((before, r["extra"]))
        array += more + [[add(x, y) for x, y in zip(*more, strict=True)]]
        labels += ["Half 1", "Half 2", "Pooled"]
    return {
        key: tuple(infer(v) for v in values)
        for key, values in zip(labels, array, strict=True)
    }


def checked(stages, direction, points):
    if "Half 1" not in stages:
        return None
    return all(
        s * direction * v["score"] * 100 >= v["n"] * points
        for name in ("Half 1", "Half 2")
        for v, s in zip(stages[name], (-1, 1), strict=True)
    )


def observed(w, coords):
    key = list(coords)
    for row in w.get("trios", ()):
        if row[:3] == key:
            return support(row[3])
    return None


def pct(x):
    return "empty" if x is None else f"{float(x):.1%}"


def interval(band):
    a, b = band
    return pct(a) if a == b else f"{pct(a)} to {pct(b)}"


def fmt(v):
    _, left, r, _ = v["cells"]
    return f"{left}/{left + r} ({pct(v['rate'])})" if left + r else "no disagreements"


def describe(w, r, coords, direction, points):
    i, j, k = coords
    stages = estimates(w, r, coords)
    print(f"Sites   {i}    {j}    {k}")
    print(f"When {i} and {k} disagree, how often does {j} match {i}?")
    print("Predictions   Original              Edited                  Left lead*")
    for name, (x, y) in stages.items():
        leads = [f"{100 * v['score'] / v['n']:+.1f}" for v in (x, y)]
        print(f"{name:<13} {fmt(x):<21} {fmt(y):<22} {leads[0]:>6}  {leads[1]:>6}")
    print("* Left-only minus right-only matches, in points over all predictions.")
    print("  A negative value means more matches with the right.")
    if direction and "Pooled" in stages:
        flag = checked(stages, direction, points)
        print(
            "The reversal cleared the cutoff in both extra halves."
            if flag
            else "The reversal did not clear the cutoff in both extra halves."
        )
    name = "Pooled" if "Pooled" in stages else "Second"
    print(f"\n{name}    What if we knew only the three site percentages?")
    print("DNA         Possible left share      Under independence")
    for label, v in zip(("Original", "Edited"), stages[name], strict=True):
        _, band, empty = v["sites"]
        print(f"{label:<11} {interval(band):<25} {pct(v['rate_product'])}")
        if empty:
            print("            No disagreements are also possible.")
    print("Ranges refer to nonempty groups. Independence is a modeling choice.")
    info = observed(w, coords)
    if info:
        print(
            f"\nOriginal measurement    {info['complete']}/{info['n']} with all three calls."
        )
        print(f"  Left share on complete disagreements    {fmt(info)}")
        print(f"  Allowing missing calls    {interval(info['conditional'])}")
        if info["empty"]:
            print("  The group can be empty.")
    elif w.get("observed"):
        print(
            "\nNo joint measurement table saved for this trio. Pair coverage can differ."
        )
    else:
        print("\nNo original measurements available.")
    print("A difference between groups cannot track a molecule over time.")


def show(doc, w, r, coords=None):
    if coords is not None:
        print("\nManual trio. Chosen after the scan.")
        describe(w, r, coords, None, doc["points"])
        return
    if "sides" not in r:
        print("No trio search for this edit.")
        return
    z = r["sides"]
    print(f"\n{z['tested']:,} trios checked    {z['skipped']:,} unresolved")
    print(
        f"Each side must lead by at least {doc['points']} points in both search batches."
    )
    for key, label in NAMES:
        item = z.get(key)
        print(f"\n{label}    {item['hits'] if item else 0:,} qualifying trios")
        if not item:
            continue
        if key == "sites":
            print(
                "Site ranking assumes independence. The table uses actual paired calls."
            )
        print(
            "Selected lead    "
            + ("right to left" if item["direction"] > 0 else "left to right")
        )
        describe(w, r, item["sites"], item["direction"], doc["points"])
