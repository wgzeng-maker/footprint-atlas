"""Fixed-depth design limits for fresh signed-lead comparisons. No new draws."""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import ceil

from triage.flags import emit, require
from .study import OUT

CUTOFF = F(1, 10)
P0 = (1 + CUTOFF) / 2
ALPHA = F(1, 20)
MISS = F(1, 10)
POWER = 1 - 2 * MISS
TARGETS = (20, 25, 30, 40)
FAMILIES = (1, 14, 742)


def masses(n, p):
    """Integer counts of binomial masses in descending order, denominator p.denominator**n."""
    require(
        isinstance(n, int) and n > 0 and isinstance(p, F) and 0 < p < 1,
        "Bad binomial law",
    )
    a, b = p.numerator, p.denominator - p.numerator
    mass = a**n
    for k in range(n, -1, -1):
        yield k, mass
        if k:
            mass = (mass * k * b) // ((n - k + 1) * a)


@dataclass(frozen=True)
class Tail:
    k: int
    fraction: F
    average: F


@lru_cache(maxsize=1024)
def tail(n, p, allowance):
    """Take exactly the top allowance of mass, using part of the boundary cell."""
    require(isinstance(allowance, F) and 0 < allowance < 1, "Bad tail allowance")
    target = allowance.numerator * p.denominator**n
    scale = allowance.denominator
    count = total = 0
    for k, v in masses(n, p):
        if (count + v) * scale >= target:
            need = target - count * scale
            return Tail(k, F(need, scale * v), F(total * scale + need * k, target))
        count += v
        total += k * v
    raise ArithmeticError("Unreachable tail")


def above(n, p, k, fraction):
    """Probability of exceeding k plus a fraction of the mass at k."""
    require(0 <= k <= n and 0 <= fraction <= 1, "Bad boundary")
    top = 0
    for j, v in masses(n, p):
        if j == k:
            return F(top + v * fraction, p.denominator**n)
        top += v
    raise ArithmeticError("Missing binomial boundary")


def best(n, p, level):
    """Most powerful size-level test for p0 versus p in the binary subfamily."""
    z = tail(n, P0, level)
    return above(n, p, z.k, z.fraction)


def slack(n, p, level):
    """Both critical values are on sums transformed from [-1,1] to [0,1]."""
    return n - tail(n, P0, level).average - tail(n, 1 - p, MISS).average


def first(condition):
    """For the two monotone size criteria only."""
    a, b = 0, 1
    while not condition(b):
        a, b = b, 2 * b
        require(b <= 16384, "Beyond this fixed design table")
    while b - a > 1:
        x = (a + b) // 2
        if condition(x):
            b = x
        else:
            a = x
    require(condition(b) and (not a or not condition(a)), "Boundary not bracketed")
    return b


def fmt(x):
    return f"{float(x):.10f}"


def design(target, family):
    """Each claim requires the prespecified signed lead on both versions."""
    require(target in TARGETS and family in FAMILIES, "Unknown design")
    level = ALPHA / family
    p = (1 + F(target, 100)) / 2
    lower = first(lambda n: best(n, p, level) >= POWER)
    n = first(lambda m: slack(m, p, level) >= 0)
    t = tail(n, P0, level)
    q = tail(n, 1 - p, MISS)
    require(1 < lower <= n and t.k < t.average and q.k < q.average, "Degenerate cutoff")
    # A version passes iff the sum of the original signed votes clears this integer.
    # Rounding up changes no decision at the available score resolution.
    return dict(
        target=target,
        claims=family,
        necessary=lower,
        best_previous=fmt(best(lower - 1, p, level)),
        best_at_floor=fmt(best(lower, p, level)),
        sufficient=n,
        slack_previous=fmt(slack(n - 1, p, level)),
        slack=fmt(slack(n, p, level)),
        null_hinge=t.k,
        miss_hinge=q.k,
        lead_points=fmt(100 * (2 * t.average / n - 1)),
        votes_single=ceil(2 * t.average - n),
        votes_block16=ceil(16 * (2 * t.average - n)),
        predictions_single=2 * n,
        predictions_block16=32 * n,
    )


def region_threshold(n):
    q = tail(n, F(1, 2), ALPHA)
    return q.k + int(q.fraction != 1)


def regional(n, p):
    k = region_threshold(n)
    return above(n, p, k, 1) if k <= n else F()


def regions():
    # Exact sign tests have jumps and power can go down with one more region.
    for percent in (70, 75, 80):
        p = F(percent, 100)
        n0 = next(n for n in range(1, 501) if regional(n, p) >= POWER)
        for n in sorted({1, 2, 5, 9, 20, 30, 40, 50, 60, 80, 100, n0 - 1, n0, n0 + 1}):
            k = region_threshold(n)
            yield dict(
                chance=percent,
                informative=n,
                first_80=int(n == n0),
                wins_required=k if k <= n else "",
                false_positive=fmt(regional(n, F(1, 2))),
                power=fmt(regional(n, p)),
            )


def run(write=False):
    rows = [design(m, f) for f in FAMILIES for m in TARGETS]
    tests = list(regions())
    for r in rows:
        print(
            r["claims"], r["target"], r["necessary"], r["sufficient"], r["lead_points"]
        )
    for r in tests:
        if r["first_80"]:
            print(r)
    emit("depth.csv", rows, write, OUT)
    emit("region_power.csv", tests, write, OUT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    run(ap.parse_args().write)
