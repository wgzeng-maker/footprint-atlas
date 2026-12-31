"""Compare the closed form with independently certified linear programs."""

from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement

from footprint_atlas import rank_grid
from patches.tables import require
from series.grid import Point, program, pair_error
from series.solve import solve
from series.study import point, reconstruct


def check(points):
    exact = program(points)
    optimum = exact.check(*solve(exact))
    fit = rank_grid.intervals([(*p.rates, p.low, p.high) for p in points])
    require(
        fit.pair == pair_error(points) and fit.shared == optimum,
        f"Disagreement at {points} for {fit} vs {optimum}",
    )
    return int(fit.extra > 0), int(fit.pair == 0 and fit.extra > 0)


def panels():
    # Unordered multisets include ties, boundaries and degenerate sites.
    tables = [point(h) for h in product(range(4), repeat=4) if sum(h) == 3]
    for k in (2, 3, 4):
        yield f"three_rows_{k}_versions", combinations_with_replacement(tables, k)
    # For each corner, allow every exact rate on the ten-count grid.
    # Include violations which no comparison of two versions detects.
    grid = []
    for x, y in product((4, 6), repeat=2):
        grid.append(
            [
                Point(F(x, 10), F(y, 10), F(z, 10), F(z, 10))
                for z in range(max(0, x + y - 10), min(x, y) + 1)
            ]
        )
    yield "rectangle", product(*grid)
    # Add bounded and unequal-depth cases with the measured reporter rates.
    series = reconstruct()
    for fixed in (False, True):
        yield (
            "bounded" if fixed else "unequal",
            (
                [point(h, fixed) for h in v[i : i + 4]]
                for v in series.values()
                for i in range(7)
            ),
        )


def run():
    for name, subsets in panels():
        bins = Counter(check(t) for t in subsets)
        extra = sum(n for (x, y), n in bins.items() if x)
        print(
            name,
            bins.total(),
            "extra",
            extra,
            "new contradiction",
            bins[1, 1],
            flush=True,
        )


if __name__ == "__main__":
    run()
