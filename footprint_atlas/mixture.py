"""Check whether two group mixtures can explain two observed means.

Input to compare() is an iterable of (first_n, first_mean, second_n, second_mean).
Use one entry per mutually exclusive pattern, with None when its count is zero.
No sampling model. A unit response must lie in [0,1].
"""

import csv
from math import fsum, isfinite
from numbers import Integral, Real

COLUMNS = ("pattern", "first_n", "first_mean", "second_n", "second_mean")
EPS = 1e-12


def _observed(n, v):
    if not isinstance(n, Integral) or isinstance(n, bool) or n < 0:
        raise ValueError("Need nonnegative integer counts")
    if not n:
        if v is not None:
            raise ValueError("Leave the mean empty for an absent pattern")
        return 0.0
    if (
        isinstance(v, bool)
        or not isinstance(v, Real)
        or not isfinite(v)
        or not 0 <= v <= 1
    ):
        raise ValueError("A represented pattern needs a mean from 0 through 1")
    return float(v)


def _limit(p, q, mean_b, upper):
    """Fractional knapsack, including categories with no B mass."""
    cells = [(x / y, x, y) for x, y in zip(p, q, strict=True) if y > 0]
    terms = [x for x, y in zip(p, q, strict=True) if upper and y == 0]
    left = mean_b
    for _, x, y in sorted(cells, reverse=upper):
        take = min(left, y)
        terms.append((take / y) * x)
        left -= take
        if not left:
            break
    if left > EPS:
        raise ValueError("Mass mismatch")
    return min(1.0, max(0.0, fsum(terms)))


def compare(rows, min_count=10):
    """Mean bounds and signed within-pattern contribution for a pair of samples.

    The joint calculation uses all observed means, weighting their differences
    by the smaller share. In the sensitivity interval both means of a pattern
    can vary freely if either group falls below min_count. The separate
    mixture check uses only counts and the two overall means.
    """
    if (
        not isinstance(min_count, Integral)
        or isinstance(min_count, bool)
        or min_count < 1
    ):
        raise ValueError("Need a positive minimum count")
    data = [(n, _observed(n, u), m, _observed(m, v)) for n, u, m, v in rows]
    na = sum(int(r[0]) for r in data)
    nb = sum(int(r[2]) for r in data)
    if not na or not nb:
        raise ValueError("Both samples must be represented")
    p = [int(r[0]) / na for r in data]
    q = [int(r[2]) / nb for r in data]
    a = fsum(x * u for x, (_, u, _, _) in zip(p, data, strict=True))
    b = fsum(y * v for y, (_, _, _, v) in zip(q, data, strict=True))
    weights = [min(x, y) for x, y in zip(p, q, strict=True)]
    common = fsum(weights)
    terms = [w * (u - v) for w, (_, u, _, v) in zip(weights, data, strict=True)]
    within = fsum(terms)
    enough = [min(n, m) >= min_count for n, _, m, _ in data]
    uncertain = fsum(w for w, ok in zip(weights, enough, strict=True) if not ok)
    fixed = fsum(v for v, ok in zip(terms, enough, strict=True) if ok)
    lower = _limit(p, q, b, False)
    upper = _limit(p, q, b, True)
    if upper + EPS < lower or abs(a - b - within) > 1 - common + EPS:
        raise ValueError("Inconsistent mixture calculation")
    return dict(
        first_n=na,
        second_n=nb,
        first=a,
        second=b,
        difference=a - b,
        shared=common,
        within=within,
        unmatched=a - b - within,
        min_count=int(min_count),
        sparse=uncertain,
        within_lo=fixed - uncertain,
        within_hi=fixed + uncertain,
        first_lo=lower,
        first_hi=upper,
        compatible=lower - EPS <= a <= upper + EPS,
    )


def from_csv(file, min_count=10):
    """Read aggregate pattern frequencies and means from an open CSV stream."""
    try:
        data = csv.DictReader(file, strict=True)
        if data.fieldnames != list(COLUMNS):
            raise ValueError("Expected header " + ",".join(COLUMNS))
        seen = set()
        rows = []
        for r in data:
            if None in r or None in r.values():
                raise ValueError("Wrong number of columns")
            name = r["pattern"].strip()
            if not name or name in seen:
                raise ValueError("Need distinct nonempty patterns")
            seen.add(name)
            pair = []
            for prefix in ("first", "second"):
                n = r[prefix + "_n"].strip()
                if not n.isdecimal():
                    raise ValueError("Counts must be nonnegative integers")
                v = r[prefix + "_mean"].strip()
                pair.extend((int(n), float(v) if v else None))
            rows.append(pair)
        return compare(rows, min_count)
    except csv.Error as exc:
        raise ValueError("Malformed pattern CSV") from exc


def show(r):
    print("First minus second, in percentage points")
    print(f"  Overall                 {r['difference'] * 100:+7.2f}")
    print(f"  Within shared patterns  {r['within'] * 100:+7.2f}")
    print(f"  Unmatched remainder     {r['unmatched'] * 100:+7.2f}")
    print(f"Shared pattern weight    {r['shared']:7.1%}")
    print(f"Allow any means with <{r['min_count']} rows in either sample")
    print(
        f"  Within contribution ranges from {r['within_lo'] * 100:+.2f} to {r['within_hi'] * 100:+.2f} points."
    )
    print("Could a fixed response for each pattern reproduce both overall means?")
    print(
        f"  Given the second mean ({r['second']:.2%}), the first could be {r['first_lo']:.2%} to {r['first_hi']:.2%}."
    )
    verdict = "Yes" if r["compatible"] else "No"
    print(f"  {verdict}. The observed first mean is {r['first']:.2%}.")
    print("This checks the summaries only. The underlying reads may still differ.")
