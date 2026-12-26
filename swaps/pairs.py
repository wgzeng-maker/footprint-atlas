"""Compact, reversible storage of anonymous single- and two-probe histograms."""

from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np

from footprint_atlas.mark_links import pair_tables
from patches.tables import data, emit, require
from mixtures.time_source import LEVELS

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
VIEWS = ("gapped", "relaxed", "complete", "unique")
REPS = BACKGROUNDS = (1, 2)
CORE = (159, 164, 190)
STEPS = tuple(range(1, 10))


def edge(slot):
    require(slot in STEPS, "Slot must be 1 through 9")
    left = 274 + (slot - 1) * 37
    return left, left + 21


def words(v):
    return "|".join(map(str, np.ravel(v)))


def parse(s):
    a = np.fromstring(s, dtype=np.int64, sep="|")
    require(
        words(a) == s and a.min() >= 0 and a.max() <= 10_000_000,
        "Malformed count or position",
    )
    return a


def key(r):
    return (
        r["series"],
        int(r["minute"]),
        int(r["rep"]),
        r["view"],
        int(r["background"]),
        int(r["sites"]),
    )


def expected(s, r):
    return set(product([s], LEVELS[s], [r], VIEWS, BACKGROUNDS, range(10)))


def filename(s, r, t):
    return f"{s}-{r}-{t}.csv.gz"


@dataclass
class Panel:
    positions: tuple
    total: int
    totals: np.ndarray
    pairs: np.ndarray

    @classmethod
    def from_counts(cls, grid, x, w):
        require(tuple(x.shape) == (len(w), len(grid)), "Position count mismatch")
        totals = np.stack([w @ (x == j) for j in range(3)], axis=1)
        pairs = pair_tables(x, w)
        return cls(tuple(map(int, grid)), int(sum(w)), totals, pairs)

    def pack(self, complete):
        require(
            not complete or self.totals[:, 2].sum() == 0, "Unexpected missing calls"
        )
        cells = self.pairs[:, 0, 0] if complete else self.pairs[:, :2, :2]
        return dict(
            total=self.total,
            positions=words(self.positions),
            margins=words(self.totals[:, :2]),
            cells=words(cells),
        )

    @classmethod
    def unpack(cls, row):
        """Recover five omitted cells from the site totals and pair intersections."""
        pos = tuple(map(int, parse(row["positions"])))
        p = len(pos)
        n = int(row["total"])
        require(
            tuple(sorted(set(pos))) == pos
            and 32 <= pos[0] < pos[-1] <= 601
            and 0 < n <= 10_000_000
            and p > 1,
            "Invalid panel grid or depth",
        )
        sizes = parse(row["margins"]).reshape(p, 2)
        totals = np.column_stack((sizes, n - sizes.sum(1)))
        i, j = np.triu_indices(p, 1)
        h = np.zeros((len(i), 3, 3), np.int64)
        v = parse(row["cells"])
        if row["view"] in ("complete", "unique"):
            require(
                not totals[:, 2].any() and v.shape == (len(i),),
                "Complete panels required",
            )
            h[:, 0, 0] = v
            h[:, 0, 1] = sizes[i, 0] - v
            h[:, 1, 0] = sizes[j, 0] - v
            h[:, 1, 1] = sizes[i, 1] - h[:, 1, 0]
        else:
            require(row["view"] in ("gapped", "relaxed"), "Unknown sample projection")
            h[:, :2, :2] = v.reshape(len(i), 2, 2)
            h[:, :2, 2] = sizes[i] - h[:, :2, :2].sum(2)
            h[:, 2, :] = totals[j] - h[:, :2, :].sum(1)
        require(
            h.min() >= 0
            and np.array_equal(h.sum(2), totals[i])
            and np.array_equal(h.sum(1), totals[j]),
            "Invalid joint cells",
        )
        return cls(pos, n, totals, h)

    def same(self, other):
        return (
            self.positions == other.positions
            and self.total == other.total
            and np.array_equal(self.totals, other.totals)
            and np.array_equal(self.pairs, other.pairs)
        )

    def subset(self, positions):
        """Upper-triangle pairs in the requested order, even if unsorted."""
        indices = tuple(self.positions.index(x) for x in positions)
        require(len(set(indices)) == len(indices) >= 2, "Distinct positions required")
        i, j = np.triu_indices(len(indices), 1)
        a, b = np.asarray(indices)[i], np.asarray(indices)[j]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        offset = lo * (2 * len(self.positions) - lo - 1) // 2 + hi - lo - 1
        h = self.pairs[offset]
        return np.where((a > b)[:, None, None], h.transpose(0, 2, 1), h)

    def at(self, i, j):
        return self.subset((i, j))[0]


def stored(s, r, minute=None):
    found = {}
    if minute is not None:
        require(minute in LEVELS[s], "Unexpected time point")
    times = LEVELS[s] if minute is None else (minute,)
    for t in times:
        for row in data(OUT / filename(s, r, t)):
            k = key(row)
            require(k not in found and k[1] == t, "Duplicate or misfiled design")
            found[k] = Panel.unpack(row)
    require(
        found.keys() == {k for k in expected(s, r) if k[1] in times},
        "Unexpected sample panel",
    )
    return found


def save(s, r, rows, write):
    require(
        {key(a) for a in rows} == expected(s, r) and len(rows) == len(expected(s, r)),
        "Incomplete replay",
    )
    for t in LEVELS[s]:
        subset = [z for z in rows if key(z)[1] == t]
        emit(filename(s, r, t), sorted(subset, key=key), write, OUT)


def load():
    return {k: v for s, r in product(LEVELS, REPS) for k, v in stored(s, r).items()}
