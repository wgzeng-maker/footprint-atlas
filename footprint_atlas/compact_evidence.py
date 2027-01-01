"""What each pair can establish with and without same-molecule information."""

from fractions import Fraction as F

from .letters import agreement, separate

KINDS = ("sites", "original", "edited", "paired")
DESCRIPTIONS = {
    "sites": "The two site percentages on each sequence already guarantee this change.",
    "original": "The original pair plus the edited site percentages suffice. The edited pair alone with the original percentages does not.",
    "edited": "The edited pair plus the original site percentages suffice. The original pair alone with the edited percentages does not.",
    "either": "The separate site percentages leave this open. Keeping the pairing on either sequence is enough.",
    "both": "This comparison needs the pairing on both sequences to guarantee the cutoff.",
    "none": "This direction and cutoff are not guaranteed by the available paired calls.",
}


def ranges(original, edited):
    """Signed change in agreement on four information sets."""
    s, t = separate(original), separate(edited)
    a, b = agreement(original), agreement(edited)

    def delta(x, y):
        return y[0] - x[1], y[1] - x[0]

    return dict(
        sites=delta(s, t), original=delta(a, t), edited=delta(s, b), paired=delta(a, b)
    )


def sufficient(intervals, sign, points):
    if sign not in (-1, 1) or not intervals or not 0 <= points <= 100:
        raise ValueError("Expected one or more batches, a direction and a cutoff")

    def certifies(a, b):
        v = a if sign == 1 else -b
        return v > 0 and v * 100 >= points

    keep = {k for k in KINDS if all(certifies(*row[k]) for row in intervals)}
    if "paired" not in keep:
        return "none"
    if "sites" in keep:
        return "sites"
    if "original" in keep and "edited" in keep:
        return "either"
    if "original" in keep:
        return "original"
    if "edited" in keep:
        return "edited"
    return "both"


def product(h):
    """Agreement under independent sites, available only for a complete table."""
    if sum(h[4:]):
        return None
    a, b, c, d = h[:4]
    n = sum(h)
    return F((a + b) * (a + c) + (c + d) * (b + d), n * n)


def assess(original, edited, direction, points):
    """One batch. Report what survives discarding co-occurrence, plus a model estimate."""
    r = ranges(original, edited)
    a, b = product(original), product(edited)
    return (
        r["sites"],
        sufficient([r], direction, points) if direction else "",
        None if a is None or b is None else b - a,
    )
