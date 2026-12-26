"""Check reporter identity, read depth and every two-probe histogram."""

from dataclasses import dataclass
from functools import cache
from itertools import combinations, product
from pathlib import Path

import numpy as np

from footprint_atlas.mark_links import (
    pair_tables,
    link_strength,
    odds_interval,
    readable,
)
from mixtures import partial, time_reads, time_source
from patches.tables import require

OUT = Path(__file__).resolve().parent / "results"
MAPPINGS = ("gapped", "relaxed")
REPS = (1, 2)
COUNTS = (5, 6, 7, 8)
KINDS = ("bridge", "same", "other", "core")
VERSIONS = ((1, 2), (2, 1), (0, 1), (0, 2))


def probes(background, count):
    """Probe offsets in the oriented reporter, matching the original projection."""
    require(background in (0, 1, 2) and count in COUNTS, "Unknown layout")
    start, period = (281, 40) if background == 0 else (274, 37)
    return tuple(
        start + period * i + offset for i in range(count) for offset in (0, 21)
    ) + (159, 164, 190)


def verify_reference(fasta):
    """Optional cross-check from the upstream reference used by mixtures.partial."""
    source = partial.availability_source.landmarks(fasta)
    for key, items in source.items():
        expect = tuple(y for x in items for y in x[1]) + tuple(time_reads.CORE)
        require(expect == probes(*key), "Unexpected probe positions")
    require(set(source) == set(product(range(3), COUNTS)), "Missing design")


def category(i, j, sites):
    if i >= 2 * sites:
        return "core"
    if j >= 2 * sites:
        return "bridge"
    return "same" if i // 2 == j // 2 else "other"


@cache
def layout(sites, kind):
    """Return pairs in the same order as the upper triangle."""
    require(kind in KINDS and sites in COUNTS, "Unknown pair class")
    return tuple(
        (i, j)
        for i, j in combinations(range(2 * sites + 3), 2)
        if category(i, j, sites) == kind
    )


@dataclass(frozen=True)
class Links:
    table: np.ndarray
    n: np.ndarray
    x: np.ndarray
    y: np.ndarray
    joint: np.ndarray
    theta: np.ndarray
    low: np.ndarray
    high: np.ndarray

    @classmethod
    def measure(cls, table):
        n, x, y, z = readable(table)
        require(
            ((x > 0) & (x < 1) & (y > 0) & (y < 1)).all(), "Degenerate empirical margin"
        )
        return cls(table, n, x, y, z, link_strength(table), *odds_interval(table))


def rows():
    def key(r):
        return tuple(r[v] for v in ("run", "method", "background", "sites"))

    previous = {key(r): r for r in time_reads.stored()}
    libraries = {
        r["run"]: (r["series"], int(r["minute"]), int(r["rep"]))
        for r in time_source.libraries()
    }
    seen = set()
    for r in partial.stored():
        s, t, rep = r["series"], int(r["minute"]), int(r["rep"])
        require((s, t, rep) == libraries[r["run"]], "Unexpected time series")
        k = s, t, rep, r["method"], int(r["background"]), int(r["sites"])
        require(k not in seen, "Duplicated sample")
        seen.add(k)
        x, w = partial.decode(r, previous[key(r)])
        if k[-1]:
            yield k, x, w
    require(
        seen
        == {
            (s, t, *v)
            for s, times in time_source.LEVELS.items()
            for t in times
            for v in product(REPS, MAPPINGS, range(3), (0, *COUNTS))
        },
        "Incomplete histogram panel",
    )


def split(table, count):
    width = 2 * count + 3
    which = np.array([category(i, j, count) for i, j in combinations(range(width), 2)])
    require(table.shape == (len(which), 3, 3), "Incomplete pair panel")
    return {kind: Links.measure(table[which == kind]) for kind in KINDS}


def load():
    data = {}
    for k, x, w in rows():
        table = pair_tables(x, w)
        for kind, group in split(table, k[-1]).items():
            data[(*k, kind)] = group
    return data
