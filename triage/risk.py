"""Finite-list audit limits for positions. The hidden label is a flag in the archive."""

from math import comb
from fractions import Fraction as F
from patches.tables import require


def escape(population, bad, sample):
    require(0 <= sample <= population and 0 <= bad <= population, "Invalid finite pool")
    return F(comb(population - bad, sample), comb(population, sample))


def minimum(population, allowed, level=F(1, 20)):
    """Rule out more than 'allowed' if the pre-sized random audit observes none."""
    require(0 <= allowed <= population and 0 < level < 1, "Invalid bound")
    if allowed == population:
        return 0
    lo, hi = 0, population
    while lo < hi:
        m = (lo + hi) // 2
        if escape(population, allowed + 1, m) <= level:
            hi = m
        else:
            lo = m + 1
    return lo


def report(results):
    for row in results:
        if (
            row["group"] != "R"
            or row["omitted"]
            or row["method"] not in ("loss_first16", "all_first16")
            or row["quarter"] != 2
        ):
            continue
        remaining = row["positions"] - int(row["keep_positions"])
        extra = row["edits"] - int(row["keep_edits"])
        for allowed in (0, 1, 2, 5, 10):
            n = minimum(remaining, allowed)
            missed = row["base_pair10"] - int(row["keep_base_pair10"])
            cost = F(extra * n * 128, remaining)
            yield dict(
                method=row["method"],
                deferred=remaining,
                allowed=allowed,
                audit=n,
                expected_extra_draws=f"{float(cost):.3f}",
                expected_total=f"{float(cost) + float(row['draws']):.3f}",
                baseline=row["baseline"],
                known_missed=missed,
                probability_zero=f"{float(escape(remaining, missed, n)):.8f}",
            )
