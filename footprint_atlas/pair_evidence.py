"""Read an old or new pair ledger with Python alone. All endpoints here are exact."""

from fractions import Fraction as F
from . import cooccurrence

EVENTS = ("joint", "within", "reverse", "excess")
LABELS = (
    "Both protected",
    "Right given left",
    "Left given right",
    "Excess over product",
)
STAGES = ("sites", "original", "both")


def _upper(n, x, X, y, Y):
    # Maximal joint count in excess of the product, times n.
    a, b = max(x, y), min(X, Y)
    if b < a:
        return b * (n - a)
    k = min(b, max(a, n // 2))
    return k * (n - k)


def _conditional(n, x, X, y, Y, one, opposite, d, possible):
    if x == 0:
        return None, None
    return (
        (F(max(0, x + y - n), x), F(min(x, Y), x)),
        (F(d, X - y + opposite + d), F(possible, possible + one)),
    )


def ranges(cells):
    """Bound each statistic from site totals alone, then with all read links."""
    cooccurrence.limits(cells)  # Require the standard nine-cell format.
    a, b, c, d, e, f, g, h, i = map(int, cells)
    n = sum(map(int, cells))
    if not n:
        raise ValueError("An empty version has no frequency")
    x, X = c + d + f, n - a - b - e
    y, Y = b + d + h, n - a - c - g
    possible = d + f + h + i
    xy = _conditional(n, x, X, y, Y, c, b, d, possible)
    yx = _conditional(n, y, Y, x, X, b, c, d, possible)
    product = cooccurrence.max_product
    return (
        (
            (F(max(0, x + y - n), n), F(min(X, Y), n)),
            xy[0],
            yx[0],
            (F(-_upper(n, x, X, n - Y, n - y), n * n), F(_upper(n, x, X, y, Y), n * n)),
        ),
        (
            (F(d, n), F(possible, n)),
            xy[1],
            yx[1],
            (
                F(a * d - product(b + e + h, c + f + g, i), n * n),
                F(product(a + e + g, d + f + h, i) - b * c, n * n),
            ),
        ),
    )


def compare(before, after):
    a, b = ranges(before)
    c, d = ranges(after)

    def difference(z, w):
        if z is None or w is None:
            return None
        return z[0] - w[1], z[1] - w[0]

    return [
        [difference(v, u), difference(v, x), difference(y, x)]
        for u, x, v, y in zip(a, b, c, d, strict=True)
    ]


def payload(before, after):
    return [
        [None if v is None else list(map(float, v)) for v in row]
        for row in compare(before, after)
    ]


def display(before, after):
    def fmt(interval):
        if interval is None:
            return "unresolved"
        a, b = (100 * float(x) for x in interval)
        return f"{a:+.1f}" if a == b else f"{a:+.1f} to {b:+.1f}"

    print("Change in percentage points, allowing every filling of missing calls")
    print(
        f"{'':19} {'Site totals':>18} {'+ original pairs':>18} {'+ both versions':>18}"
    )
    for name, row in zip(LABELS, compare(before, after), strict=True):
        print(f"{name:19} " + " ".join(f"{fmt(bounds):>18}" for bounds in row))
    for label, h in (("Original", before), ("Alternative", after)):
        left, right = h[2] + h[3], h[1] + h[3]
        print(
            f"{label} complete rows {sum(h[:4])}, protected at left {left}, "
            f"protected at right {right}."
        )
    print(
        "The screen sets aside groups with fewer than five complete rows in either version."
    )
    print(
        "Given left means among rows protected at the left position. Reverse for right."
    )
    print("Excess subtracts the product of the two protected fractions.")
    print("These are ranges for the rows in hand. They exclude sampling uncertainty.")
