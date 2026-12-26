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
ALL_STAGES = ("sites", "original", "alternative", "both")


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


def compare(before, after, *, both_orders=False):
    a, b = ranges(before)
    c, d = ranges(after)

    def difference(z, w):
        if z is None or w is None:
            return None
        return z[0] - w[1], z[1] - w[0]

    if both_orders:
        return [
            [difference(v, u), difference(v, x), difference(y, u), difference(y, x)]
            for u, x, v, y in zip(a, b, c, d, strict=True)
        ]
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


def explain(after, before=None):
    """Contrast what is needed to count a pattern with simple predictions.

    Input consists of one or two DNA comparisons (reference, alternative).
    The optional comparison is subtracted from the main one. Site frequencies
    in the independence forecast concern jointly readable rows. All interval
    columns concern the complete retained sample, with each known call fixed.
    """
    from .fixed_marks import fractions

    def delta(positive, negative):
        if positive is None or negative is None:
            return None
        return positive[0] - negative[1], positive[1] - negative[0]

    def components(pair):
        if any(sum(h[:4]) == 0 for h in pair):
            raise ValueError("Expected jointly readable data in each table")

        def independent(h):
            a, b, c, d = h[:4]
            n = int(a + b + c + d)
            left, right = F(int(c + d), n), F(int(b + d), n)
            return left * right, right if left else None, left if right else None

        x, y = pair
        effects = compare(x, y, both_orders=True)
        original, edited = fractions(x), fractions(y)
        model_a, model_b = independent(x), independent(y)
        result = {}
        for j, event in enumerate(EVENTS[:3]):
            for tag, v in zip(ALL_STAGES, effects[j], strict=True):
                result[event + "_" + tag] = v
            result[event + "_quota"] = delta(edited[j], original[j])
            a, b = model_a[j], model_b[j]
            result[event + "_independent"] = (
                None if a is None or b is None else (b - a, b - a)
            )
        return result

    h = components(after)
    if before is not None:
        ref = components(before)
        h = {k: delta(z, ref[k]) for k, z in h.items()}
    return {
        k: (
            None
            if z is None
            else float(z[0])
            if k.endswith("_independent")
            else tuple(map(float, z))
        )
        for k, z in h.items()
    }
