"""Select interpretable, frozen labels using only the discovery sample.

Coordinates are base offsets. Excluded intervals constrain placements, not
just the set of marks. No interval may bridge two separate segments.
"""

from dataclasses import dataclass
import numpy as np

from . import annotation as ann
from . import dominance as order
from .core import check
from .patch_bounds import Block, Tally, positive

HUMAN = ((-512, -33), (33, 511))
FAMILIES = ("site", "pair", "short", "long", "flanked", "count", "full")
LENGTHS = {"site": 1, "short": 15, "long": 147, "flanked": 45}


@dataclass(frozen=True)
class Span:
    width: int
    minimum: int
    flank: bool = False
    fraction: tuple[int, int] = (1, 2)

    def __post_init__(self):
        check(positive(self.minimum) <= positive(self.width), "Minimum exceeds width")
        a, b = self.fraction
        check(
            positive(a) <= positive(b), "Use a fraction between zero (excluded) and one"
        )
        check(type(self.flank) is bool, "Expected a flanking option")


SPANS = {
    "site": Span(1, 1),
    "short": Span(15, 3),
    "long": Span(147, 10),
    "flanked": Span(15, 3, True),
}


def grid(pos, segments):
    p = np.asarray(pos)
    check(
        p.ndim == 1 and p.dtype.kind in "iu" and len(p) > 0 and np.all(p[1:] > p[:-1]),
        "Positions must be strictly increasing integers",
    )
    ok = np.zeros(len(p), dtype=bool)
    previous = None
    for a, b in segments:
        check(
            type(a) is int
            and type(b) is int
            and a <= b
            and (previous is None or a > previous),
            "Expected ordered, disjoint inclusive intervals",
        )
        ok |= (p >= a) & (p <= b)
        previous = b
    check(ok.all(), "A target falls outside the allowed spans")
    return p


@dataclass(frozen=True)
class Part:
    columns: tuple[int, ...]
    k: int
    success: int = 1

    def __post_init__(self):
        check(
            positive(self.k) <= len(self.columns)
            and self.success in (0, 1)
            and all(
                a >= 0 and (i == 0 or self.columns[i - 1] < a)
                for i, a in enumerate(self.columns)
            ),
            "Invalid columns, threshold or orientation",
        )


@dataclass(frozen=True)
class Event:
    """Use disjoint threshold parts, or one unrestricted increasing rule."""

    parts: tuple[Part, ...] = ()
    full: order.Label | None = None

    def __post_init__(self):
        cols = [i for part in self.parts for i in part.columns]
        check(
            (bool(cols) == (self.full is None)) and len(cols) == len(set(cols)),
            "Use a rule or disjoint blocks",
        )

    def sample(self, rows):
        x = np.asarray(rows)
        check(
            x.ndim == 2 and min(x.shape) > 0 and np.isin(x, [-1, 0, 1]).all(),
            "Expected a matrix of 0, 1 or -1",
        )
        n = len(x)
        if self.full is not None:
            check(
                all(mask.bit_length() <= x.shape[1] for mask in self.full.clauses),
                "Rule exceeds grid",
            )
            lo, hi = ann.measured(x)
            return Tally(n, self.full.count(lo), self.full.count(hi)), ()
        definite = possible = np.ones(n, dtype=bool)
        blocks = []
        for part in self.parts:
            check(part.columns[-1] < x.shape[1], "Block exceeds grid")
            y = x[:, part.columns]
            yes = y == part.success
            maybe = yes | (y < 0)
            definite = definite & (yes.sum(axis=1) >= part.k)
            possible = possible & (maybe.sum(axis=1) >= part.k)
            blocks.append(
                Block(
                    part.k,
                    tuple(
                        Tally(n, int(a), int(b))
                        for a, b in zip(yes.sum(0), maybe.sum(0), strict=True)
                    ),
                )
            )
        return Tally(n, int(definite.sum()), int(possible.sum())), tuple(blocks)


@dataclass(frozen=True)
class Choice:
    family: str
    event: Event | None
    difference: float  # alternative minus reference
    left: int | None = None
    right: int | None = None
    searched: int | None = None
    tied: int | None = None

    @property
    def sign(self):
        return int(np.sign(self.difference))

    @property
    def tags(self):
        if not self.event:
            return "unresolved"
        if self.event.full is not None:
            return "full"
        return " ".join(
            f"{p.k}/{len(p.columns)}{'P' if p.success else 'A'}"
            for p in self.event.parts
        )


def leader(score):
    check(
        score.ndim == 1 and len(score) and np.isfinite(score).all(),
        "Need candidate scores",
    )
    level = abs(score)
    idx = int(level.argmax())
    return idx, int((level == level[idx]).sum())


class Windows:
    def __init__(self, pos, spec, segments=HUMAN):
        self.pos = grid(pos, segments)
        self.spec = spec
        self.order = (0, 1, 0) if spec.flank else (1,)
        self.size = spec.width * len(self.order)
        raw = np.concatenate(
            [np.arange(a, b - self.size + 2, dtype=np.int64) for a, b in segments]
        )
        bounds = np.searchsorted(
            self.pos, raw[:, None] + spec.width * np.arange(len(self.order) + 1)
        )
        valid = (np.diff(bounds, axis=1) >= spec.minimum).all(1)
        self.starts = raw[valid]
        self.bounds = bounds[valid]
        num, den = spec.fraction
        self.k = (np.diff(self.bounds, axis=1) * num + den - 1) // den

    def event(self, index):
        r = self.bounds[index]
        return Event(
            tuple(
                Part(tuple(range(a, b)), int(k), s)
                for a, b, k, s in zip(
                    r[:-1], r[1:], self.k[index], self.order, strict=True
                )
            )
        )

    def tally(self, x):
        """Linear-time sliding counts at all placements for binary rows."""
        check(
            x.ndim == 2 and x.shape[1] == len(self.pos) and np.isin(x, [0, 1]).all(),
            "Need complete binary pilot calls",
        )
        sums = np.pad(x.cumsum(axis=1, dtype=np.int64), ((0, 0), (1, 0)))
        units = np.diff(sums[:, self.bounds], axis=2)
        pop = np.where(self.order, units, np.diff(self.bounds, axis=1) - units)
        return (pop >= self.k).all(2).sum(0)

    def pick(self, family, score, i=None):
        if not len(self.starts):
            return Choice(family, None, 0.0, searched=0, tied=0)
        if i is None:
            i, tied = leader(score)
        else:
            tied = None
        left = int(self.starts[i])
        return Choice(
            family,
            self.event(i),
            float(score[i]),
            left,
            left + self.size - 1,
            len(self.starts),
            tied,
        )

    def mirror(self, chosen):
        """Index of a valid opposite-side comparison. No measured calls enter."""
        start = chosen.left
        end = chosen.right
        check(
            start is not None and end is not None and start * end > 0,
            "Center-spanning placement",
        )
        ix = np.flatnonzero(
            self.starts > 0 if end < 0 else self.starts + self.size - 1 < 0
        )
        if not len(ix):
            return None
        distance = abs(self.starts[ix] + end)
        count = sum(len(p.columns) for p in chosen.event.parts)
        gap = abs(self.bounds[ix, -1] - self.bounds[ix, 0] - count)
        return int(ix[np.lexsort((self.starts[ix], gap, distance))[0]])

    def prediction(self, profiles):
        """Score each location using marginal probabilities, without sample calls."""
        p = np.asarray(profiles, dtype=float)
        check(
            p.shape == (2, len(self.pos)) and np.all((0 <= p) & (p <= 1)),
            "Expected two marginal probabilities per site",
        )
        check(len(self.order) == 1, "Use one protected block for forecasts")
        a, b = self.bounds.T
        change = p[1] - p[0]
        if self.size == 1:
            return {mode: change[a] for mode in ("independent", "mean")}
        z = np.r_[0.0, change.cumsum()]
        independent = tail_difference(p, a, b, self.k[:, 0])
        return dict(independent=independent, mean=(z[b] - z[a]) / (b - a))


def tail_difference(p, a, b, k):
    """Compute the contrast without subtracting two nearly saturated tails.

    For each threshold r, the running difference obeys
    D'(r) = (1-v) D(r) + v D(r-1) + (v-u) P_first(S=r-1)
    when adding a site whose two probabilities are u and v. D(0) is zero.
    """
    if not len(a):
        return np.empty(0)
    length = b - a
    width = int(k.max())
    mass = np.zeros((len(a), width), dtype=float)
    delta = np.zeros((len(a), width + 1), dtype=float)
    mass[:, 0] = 1
    for step in range(int(length.max())):
        u, v = p[:, np.minimum(a + step, b - 1)] * (step < length)
        u, v = u[:, None], v[:, None]
        m = min(width, step + 1)
        delta[:, 1 : m + 1] = (
            (1 - v) * delta[:, 1 : m + 1] + v * delta[:, :m] + (v - u) * mass[:, :m]
        )
        e = min(m, width - 1)
        mass[:, 1 : e + 1] = (1 - u) * mass[:, 1 : e + 1] + u * mass[:, :e]
        mass[:, 0] *= 1 - u[:, 0]
    return delta[np.arange(len(a)), k]


def choose(pos, ref, alt, segments=HUMAN, spans=SPANS):
    """First winner in the listed order. Only complete early rows may enter."""
    pos = grid(pos, segments)
    a, b = np.asarray(ref), np.asarray(alt)
    check(
        a.ndim == 2
        and a.shape == b.shape
        and len(a) > 0
        and a.shape[1] == len(pos)
        and np.isin(a, [0, 1]).all()
        and np.isin(b, [0, 1]).all(),
        "Need two balanced, complete pilot matrices",
    )
    n, w = a.shape
    ij = np.triu_indices(w, 1)
    before = ann.margins(a, ij)
    after = ann.margins(b, ij)
    out = {}
    for name in ("site", "pair", "count"):
        delta = after[name][1:] - before[name][1:]
        i, tied = leader(delta)
        start = end = None
        if name == "count":
            event = Event((Part(tuple(range(w)), i + 1),))
        elif i < w:
            start = end = int(pos[i])
            event = Event((Part((i,), 1),))
        else:
            mode, j = divmod(i - w, len(ij[0]))
            cols = tuple(int(v[j]) for v in ij)
            start, end = (int(pos[h]) for h in cols)
            event = Event((Part(cols, 2 - mode),))
        out[name] = Choice(name, event, int(delta[i]) / n, start, end, len(delta), tied)
    for family in ("short", "long", "flanked"):
        scan = Windows(pos, spans[family], segments)
        out[family] = scan.pick(family, (scan.tally(b) - scan.tally(a)) / n)
    contrast = order.contrast(ann.words(a), ann.words(b))
    up, inc = contrast.best()
    down, dec = contrast.reverse().best()
    label, score = (up, inc) if inc >= dec else (down, -dec)
    out["full"] = Choice("full", Event(full=label), float(score))
    return tuple(out[k] for k in FAMILIES)
