"""Check the actual displayed statistic on measured originals with shared missing calls."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from statistics import mean

from .study import OUT
from .terminal import read
from triage.flags import unpack, data, emit, require
from triage.direct import counts


@dataclass(frozen=True)
class Link:
    i: int
    j: int
    n: int
    seen: int
    agrees: int
    paired: F
    independent: F

    @property
    def y(self):
        return F(self.agrees, self.seen)

    @property
    def missing(self):
        return self.n - self.seen

    def target(self, extra):
        return F(self.agrees + extra, self.n)

    def delta(self, value):
        return (self.paired - self.independent) * (
            self.paired + self.independent - 2 * value
        )

    def hidden_bias(self, extra):
        return abs(F(extra, self.missing) - self.y) if self.missing else F(0)


def options(calls, edges):
    """Bit k = 1 if incomplete edge k agrees under a completion of THIS molecule."""
    unresolved = [
        (1 << k, i, j) for k, (i, j) in enumerate(edges) if not calls[i] or not calls[j]
    ]
    if not unresolved:
        return (0,)
    todo = [i for i, a in enumerate(calls) if a == 0]
    choices = set()
    for bits in product((1, 2), repeat=len(todo)):
        z = list(calls)
        for i, t in zip(todo, bits, strict=True):
            z[i] = t
        choices.add(sum(k for k, i, j in unresolved if z[i] == z[j]))
    return tuple(sorted(choices))


@dataclass
class Window:
    key: str
    links: list[Link]
    groups: Counter

    def delta(self, extra):
        """Mean difference in squared errors allowing one number of unknown agreements per pair."""
        return mean(
            link.delta(link.target(x))
            for link, x in zip(self.links, extra, strict=True)
        )

    def extremes(self):
        """Exact simultaneous score endpoints. Constraints apply separately on each row."""
        low = high = self.delta([0] * len(self.links))
        unit = [
            2 * (link.independent - link.paired) / link.n / len(self.links)
            for link in self.links
        ]

        def contribution(bits):
            return sum((d for k, d in enumerate(unit) if bits & (1 << k)), F(0))

        for choices, n in self.groups.items():
            scores = list(map(contribution, choices))
            low += min(scores) * n
            high += max(scores) * n
        return low, high

    def independent_extremes(self):
        intervals = [
            sorted([e.delta(e.target(0)), e.delta(e.target(e.missing))])
            for e in self.links
        ]
        return tuple(map(mean, zip(*intervals, strict=True)))


def panels():
    # 0 missing, 1 accessible, 2 protected in the measured archive.
    model = unpack()
    measured = {
        r["window"]: r for r in data(OUT.parents[1] / "footprint_atlas/mouse.csv.gz")
    }
    for w in read()["windows"]:
        pairs = w["selected"]
        if not pairs:
            continue
        key = w["name"]
        r = measured[key]
        m = int(r["rows"])
        grid = list(map(int, r["sites"].split("|")))
        p = sorted({x for a in pairs for x in a})
        edges = [tuple(p.index(x) for x in a) for a in pairs]
        raw = bytes.fromhex(r["calls"])
        z = [raw[grid.index(x) :: len(grid)] for x in p]
        require(all(len(a) == m for a in z), "Original counts changed")
        patterns = Counter(zip(*z, strict=True))
        groups = Counter()
        for row, n in patterns.items():
            groups[options(row, edges)] += n
        for depth in (64, 192):
            links = []
            for (i, j), (s, t) in zip(pairs, edges, strict=True):
                seen = sum(n for row, n in patterns.items() if row[s] and row[t])
                agrees = sum(
                    n for row, n in patterns.items() if row[s] and row[s] == row[t]
                )
                require(seen > 0, "No readable originals")
                a, b, c, d = counts(model[key]["WT"], i, j, 0, depth)
                paired = F(a + d, depth)
                ind = F((a + b) * (a + c) + (c + d) * (b + d), depth * depth)
                links.append(Link(i, j, m, seen, agrees, paired, ind))
            yield depth, Window(key, links, groups)


def tables(w, depth):
    for e in w.links:
        yield dict(
            window=w.key,
            depth=depth,
            left=e.i,
            right=e.j,
            originals=e.n,
            readable=e.seen,
            agree=e.agrees,
            paired=str(e.paired),
            independent=str(e.independent),
            paired_outside=int(not e.target(0) <= e.paired <= e.target(e.missing)),
            product_outside=int(
                not e.target(0) <= e.independent <= e.target(e.missing)
            ),
        )


def score(windows, depth, by_region=True, only="", omit=""):
    active = (
        [w for w in windows if not w.key.startswith(omit) or not omit]
        if not only
        else [w for w in windows if w.key.startswith(only)]
    )
    weights = [1 if by_region else len(w.links) for w in active]

    def weighted(values):
        return sum(x * y for x, y in zip(values, weights, strict=True)) / sum(weights)

    def error(attr):
        return weighted(
            mean((e.y - getattr(e, attr)) ** 2 for e in w.links) for w in active
        )

    pair = error("paired")
    ind = error("independent")
    lo, hi = map(weighted, zip(*(w.extremes() for w in active), strict=True))
    a, b = map(weighted, zip(*(w.independent_extremes() for w in active), strict=True))
    require(a <= lo <= hi <= b, "Bad shared bounds")
    measures = dict(
        independent=ind,
        paired=pair,
        difference=pair - ind,
        minimum=lo,
        maximum=hi,
        separate_min=a,
        separate_max=b,
    )
    return dict(
        depth=depth,
        weight="regions" if by_region else "pairs",
        only=only,
        omit=omit,
        regions=len(active),
        pairs=sum(len(w.links) for w in active),
        molecules=sum(w.links[0].n for w in active),
        wins=sum(sum(e.delta(e.y) for e in w.links) < 0 for w in active),
        **{k: f"{float(10000 * v):.8f}" for k, v in measures.items()},
    )


def run(write=False):
    rows = list(panels())
    pairs = []
    scores = []
    for depth in (64, 192):
        group = [w for d, w in rows if d == depth]
        for w in group:
            pairs.extend(tables(w, depth))
        for label in ("", "R", "W"):
            for by in (True, False):
                scores.append(score(group, depth, by, only=label))
        for w in group:
            scores.append(score(group, depth, only=w.key))
            scores.append(score(group, depth, omit=w.key))
    emit("original_pairs.csv", pairs, write, OUT)
    emit("original_scores.csv", scores, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
