"""Protection pairing among two reads that differ at both positions.

Exact extrema over the missing calls for one pair, in constant time per table.
This statistic is conditional on discordance at both sites, whereas the main
screen's agreement uses one molecule and counts all four joint outcomes.
"""

from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral

COMPLETE = ("00", "01", "10", "11")
PARTIAL = ("0x", "1x", "x0", "x1", "xx")


@dataclass(frozen=True)
class Pairing:
    observed: Fraction | None
    same: int
    split: int
    lower: Fraction | None
    upper: Fraction | None
    guaranteed: bool

    @property
    def informative(self):
        return self.same + self.split


def ratio(a, b):
    return Fraction(a, a + b) if a + b else None


def max_product(a, b, wild):
    """Allocate wild calls so the two counts are as equal as possible."""
    n = a + b + wild
    x = min(a + wild, max(a, n // 2))
    return x * (n - x)


def limits(cells):
    """Order is 00, 01, 10, 11, 0?, 1?, ?0, ?1, ??.

    For a minimum, every partially observed row can enter an off-diagonal
    cell. Moving any such row out of a diagonal cell weakly decreases the
    numerator and increases the competing product. Reverse for the maximum.
    Both extrema are attainable when the discordant-read event is possible.
    """
    if len(cells) != 9 or any(
        isinstance(x, bool) or not isinstance(x, Integral) or x < 0 for x in cells
    ):
        raise ValueError("Expected nine nonnegative counts")
    a, b, c, d, ox, ix, xo, xi, xx = map(int, cells)
    same = a * d
    split = b * c
    high_same = max_product(a + ox + xo, d + ix + xi, xx)
    high_split = max_product(b + ox + xi, c + ix + xo, xx)
    low = ratio(same, high_split)
    high = ratio(high_same, split)
    if high_same and not high_split:
        low = high = Fraction(1)
    if high_split and not high_same:
        low = high = Fraction(0)
    # In a binary table without a complementary pair, one site is constant.
    # A constant site is possible exactly when one of its known calls is absent.
    forced = min(a + b + ox, c + d + ix, a + c + xo, b + d + xi) > 0
    return Pairing(ratio(same, split), same, split, low, high, forced)


def payload(cells):
    """Represent undefined values as missing. Never divide by zero for display."""
    result = limits(cells)
    return dict(
        same=result.same,
        split=result.split,
        guaranteed=result.guaranteed,
        **{
            k: float(v) if v is not None else None
            for k, v in (
                ("q", result.observed),
                ("low", result.lower),
                ("high", result.upper),
            )
        },
    )


def display(result, *, prediction=False):
    """Describe the complete case and the status under all completions."""
    value = (
        "no informative pair"
        if result.observed is None
        else f"{float(result.observed):.1%} "
        + ("predicted" if prediction else "observed")
    )
    if result.lower is None:
        kind = "draws" if prediction else "reads"
        return f"No two {kind} can differ at both sites."
    span = f"{float(result.lower):.1%} to {float(result.upper):.1%}"
    caveat = "" if result.guaranteed else " if defined, possibly no support"
    comparisons = f"{result.same} same, {result.split} split"
    return f"{value}   {span}{caveat}   {comparisons}"
