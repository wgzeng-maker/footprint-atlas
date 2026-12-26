"""Paired reporter comparisons, all eligible pairs at each replacement."""

from dataclasses import dataclass
from functools import cache
from itertools import product
import numpy as np

from footprint_atlas.mark_links import readable, excess_interval, link_strength
from patches.tables import require
from .pairs import BACKGROUNDS, REPS, STEPS, CORE, LEVELS, VIEWS, edge

ROLES = ("changed", "other", "promoter")


def settings():
    for s, times in LEVELS.items():
        for t, r, m, b in product(times, REPS, VIEWS, BACKGROUNDS):
            yield (s, t, r, m, b)


def describe(key):
    return dict(
        zip(("series", "minute", "rep", "view", "background"), key, strict=True)
    )


@cache
def targets(k, role):
    if role == "changed":
        return (edge(k),)
    if role == "other":
        return tuple(edge(i) for i in STEPS if i != k)
    require(role == "promoter", "Unknown link")
    return tuple(product(edge(k), CORE))


@dataclass
class Joint:
    total: np.ndarray
    n: np.ndarray
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    log_odds: np.ndarray
    low: np.ndarray
    high: np.ndarray
    excess_low: np.ndarray
    excess_high: np.ndarray

    @classmethod
    def given(cls, t):
        # Unmarked comes first for the scoring event.
        cells = t[..., [1, 0, 2], :][..., [1, 0, 2]]
        n, x, y, z = readable(cells)
        total = t.sum(axis=(-1, -2))
        return cls(
            total,
            n,
            x,
            y,
            z,
            link_strength(t),
            t[..., 1, 1] / total,
            t[..., 1:, 1:].sum(axis=(-1, -2)) / total,
            *excess_interval(t),
        )

    def excess(self):
        return self.z - self.x * self.y


@dataclass
class Comparison:
    before: Joint
    after: Joint

    def effects(self):
        a, b = self.before, self.after
        return dict(
            change=b.z - a.z,
            low=b.low - a.high,
            high=b.high - a.low,
            product=b.x * b.y - a.x * a.y,
            extra=b.excess() - a.excess(),
            extra_low=b.excess_low - a.excess_high,
            extra_high=b.excess_high - a.excess_low,
        )


def read_slots(panels, key, role):
    def at(r):
        # Use 9 x links arrays, holding slot order fixed for both versions.
        return Joint.given(
            np.stack(
                [
                    [panels[(*key, k - 1 + r)].at(i, j) for i, j in targets(k, role)]
                    for k in STEPS
                ]
            )
        )

    return Comparison(at(0), at(1))


def ranks(delta, position, which):
    """Number strictly ahead and tied in absolute size, including the chosen pair."""
    z = abs(delta)
    d = z[position]
    # Record numerical ties separately rather than breaking them by order.
    return int(((z > d + 1e-13) & which).sum()), int(
        ((abs(z - d) <= 1e-13) & which).sum()
    )


def rank_all(panels, key):
    for k in STEPS:
        a, b = panels[(*key, k - 1)], panels[(*key, k)]
        left, right = edge(k)
        positions = tuple(sorted(set(a.positions) & set(b.positions)))
        lost = sorted(set(a.positions) - set(positions))
        require(
            len(lost) == 2
            and len(positions) == len(b.positions)
            and left in positions
            and right in positions,
            "Changing grid",
        )
        i, j = np.triu_indices(len(positions), 1)
        x, y = np.asarray(positions)[i], np.asarray(positions)[j]
        (index,) = np.nonzero((x == left) & (y == right))[0]
        before, after = a.subset(positions), b.subset(positions)
        z = Comparison(Joint.given(before), Joint.given(after))
        row = dict(
            **describe(key),
            slot=k,
            left=left,
            right=right,
            lost1=lost[0],
            lost2=lost[1],
            shared=len(positions),
            n0=a.total,
            n1=b.total,
            min0=int(z.before.n.min()),
            min1=int(z.after.n.min()),
        )
        for label, g in (("before", z.before), ("after", z.after)):
            row[label + "_n"] = int(g.n[index])
            row[label + "_left"] = float(g.x[index])
            row[label + "_right"] = float(g.y[index])
            row[label + "_both"] = float(g.z[index])
            row[label + "_strength"] = float(g.log_odds[index])
        vals = z.effects()
        for field, u in vals.items():
            row[field] = float(u[index])
        # Same separation and same sequenced end for the closest control.
        for name, idx in [
            ("all", np.ones_like(x, dtype=bool)),
            ("near", (x >= 256) & (abs(y - x - 21) <= 4)),
            ("slots", np.isin(x, [edge(r)[0] for r in STEPS]) & (y - x == 21)),
        ]:
            row[name] = int(idx.sum())
            for metric in ("change", "extra"):
                tag = f"{name}_{metric}"
                row[tag + "_ahead"], row[tag + "_tied"] = ranks(
                    vals[metric], index, idx
                )
        yield row
