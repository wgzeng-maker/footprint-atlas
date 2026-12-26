"""Exact two-list likelihood ranking with boundary randomization and integer ties."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import accumulate
from math import gcd, log


def lists(events, max_states=30000):
    """Split factors into balanced products, removing scale factors at each step."""
    half = [{1: 1}, {1: 1}]
    observed = 1
    for weights, actual in sorted(events, key=lambda t: -len(t[0])):
        n = gcd(*(w for w, r in weights))
        d = gcd(*(r for w, r in weights))
        if n <= 0 or d <= 0 or not any(r == actual for w, r in weights):
            raise ValueError("Invalid likelihood factors")
        current = Counter()
        for w, r in weights:
            if min(w, r) <= 0:
                raise ValueError("Positive null multiplicity and alternative required")
            current[r // d] += w // n
        observed *= actual // d
        if len(current) == 1:
            continue
        side = int(len(half[1]) < len(half[0]))
        if len(half[side]) * len(current) > max_states:
            raise ValueError("Two-list exact comparison too large")
        out = Counter()
        for a, b in half[side].items():
            for r, w in current.items():
                out[a * r] += b * w
        half[side] = out
    half.sort(key=len)
    return sorted(half[0].items()), sorted(half[1].items()), observed


def likelihood(events, denominator=20):
    """Exact power at size 1/denominator under the forecast, and two inclusive tails.

    Each half contains distinct positive likelihood factors plus null weights.
    Row i is the sorted list of all products with the left factor x[i]. Count
    an entire suffix or prefix at once. A candidate threshold splits the rows
    into intervals, whose midpoints choose the next threshold by weighted median.
    """
    if type(denominator) is not int or denominator < 2:
        raise ValueError("Use an integer size denominator of at least two")
    left, right, observed = lists(events)
    y = [r for r, w in right]
    mass = list(accumulate((w for r, w in right), initial=0))
    alt = list(accumulate((r * w for r, w in right), initial=0))
    total = mass[-1] * sum(w for r, w in left)
    other = alt[-1] * sum(r * w for r, w in left)

    def split(pivot, intervals):
        # Each band [below,above) contains exactly the right factors giving a tie.
        null_low = null_equal = alt_low = alt_equal = 0
        bands = []
        for (x, w), (a, b) in zip(left, intervals, strict=True):
            if a >= b:
                below = above = a
            else:
                q, r = divmod(pivot, x)
                above = bisect_right(y, q, a, b)
                below = above - int(above > a and r == 0 and y[above - 1] == q)
            bands.append((below, above))
            null_low += w * mass[below]
            null_equal += w * (mass[above] - mass[below])
            alt_low += w * x * alt[below]
            alt_equal += w * x * (alt[above] - alt[below])
        return bands, null_low, null_equal, alt_low, alt_equal

    spans = [(0, len(y))] * len(left)
    _, nl, ne, al, ae = split(observed, spans)
    if min(ne, ae) <= 0 or ae != observed * ne:
        raise ValueError("Observation absent")
    # Need enough mass strictly above the pivot, then a fraction of the ties.
    while True:
        choices = sorted(
            (x * y[(a + b) // 2], b - a)
            for (x, w), (a, b) in zip(left, spans, strict=True)
            if a < b
        )
        if not choices:
            raise ValueError("Empty likelihood ranking")
        mid = sum(k for v, k in choices)
        for pivot, k in choices:
            mid -= 2 * k
            if mid <= 0:
                break
        bands, low, same, base, tie = split(pivot, spans)
        if same <= 0 or tie != pivot * same:
            raise ValueError("Tie count mismatch")
        need = total - denominator * (total - low - same)
        if 0 <= need <= denominator * same:
            good = denominator * (other - base - tie) + need * pivot
            break
        if need < 0:
            spans = [(hi, b) for (a, b), (lo, hi) in zip(spans, bands, strict=True)]
        else:
            spans = [(a, lo) for (a, b), (lo, hi) in zip(spans, bands, strict=True)]
    return dict(
        power=Fraction(good, denominator * other),
        tail=Fraction(total - nl, total),
        reverse=Fraction(al + ae, other),
        ratio=Fraction(total * observed, other),
    )


def summarize(trials):
    values = likelihood([(t.factors, t.actual) for t in trials])
    ratio = values.pop("ratio")
    return dict(**{k: float(v) for k, v in values.items()}, lr=log(float(ratio)))
