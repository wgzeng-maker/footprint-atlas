"""Enumerate full four-position histograms with exactly the observed pair tables."""

from itertools import product
from math import factorial, log, prod

import numpy as np

from arrangement import compact, predictions
from records_io import LIBS, VERSIONS, check, load, write_csv

# A bit mask also indexes the intersection count of its protected positions.
BY_SIZE = tuple(tuple(i for i in range(16) if i.bit_count() == j) for j in range(5))
SUBSETS = tuple(tuple(m for m in range(16) if m & w == m) for w in range(16))
SUPERSETS = tuple(tuple(m for m in range(16) if m & w == w) for w in range(16))
SIGNS = tuple((-1) ** i.bit_count() for i in range(16))


def intersections(hist):
    return [sum(hist[m] for m in group) for group in SUPERSETS]


def totals(hist):
    return tuple(sum(hist[i] for i in g) for g in BY_SIZE)


def triple_bounds(counts, k):
    """Nonnegativity of all eight cells in the three-position projection."""
    a, b, c = [s for s in SUBSETS[k] if s.bit_count() == 1]
    ab, ac, bc = counts[a + b], counts[a + c], counts[b + c]
    x, y, z = counts[a], counts[b], counts[c]
    low = max(0, ab + ac - x, ab + bc - y, ac + bc - z)
    high = min(ab, ac, bc, counts[0] - x - y - z + ab + ac + bc)
    return range(low, high + 1)


def alternatives(hist):
    """Möbius inversion leaves four triple counts and the all-protected count.

    Loop over feasible triple projections. With the quadruple count q
    unknown, every remaining histogram cell is a constant plus or minus q.
    Its nonnegativity gives one exact bound on q. Every emitted table occurs once.
    """
    check(
        len(hist) == 16 and all(isinstance(x, int) and x >= 0 for x in hist),
        "Invalid histogram",
    )
    t = intersections(hist)
    t[15] = 0
    for triples in product(*(triple_bounds(t, k) for k in BY_SIZE[3])):
        for k, v in zip(BY_SIZE[3], triples, strict=True):
            t[k] = v
        base = [
            SIGNS[i] * sum(SIGNS[m] * t[m] for m in g) for i, g in enumerate(SUPERSETS)
        ]
        low = max(-x for x, s in zip(base, SIGNS, strict=True) if s > 0)
        high = min(x for x, s in zip(base, SIGNS, strict=True) if s < 0)
        for q in range(low, high + 1):
            candidate = tuple(x + q * s for x, s in zip(base, SIGNS, strict=True))
            check(
                all(
                    sum(candidate[m] for m in SUPERSETS[j]) == t[j]
                    for j in (0, *BY_SIZE[1], *BY_SIZE[2])
                ),
                "Broken projection",
            )
            yield candidate


def labeled(hist, fixed):
    numerator = (
        prod(factorial(k) for k in totals(hist)) if fixed else factorial(sum(hist))
    )
    return numerator // prod(factorial(k) for k in hist)


def score(hist, weights):
    """Return conditional gains over any log-pairwise model, in both experiments."""
    hist = tuple(hist)
    logw = np.log(np.atleast_2d(weights))
    check(
        logw.shape[1] == 16 and np.all(np.isfinite(logw)),
        "Positive four-site weights required",
    )
    choices = list(alternatives(hist))
    check(choices.count(hist) == 1, "Observed histogram missing or repeated")
    goal = totals(hist)
    out = []
    for fixed in (False, True):
        subset = [c for c in choices if not fixed or totals(c) == goal]
        counts = [labeled(c, fixed) for c in subset]
        relative = (np.array(subset) - hist) @ logw.T
        lognull = np.array([log(x) for x in counts]) - log(sum(counts))
        gain = -np.logaddexp.reduce(relative + lognull[:, None], axis=0)
        if len(subset) == 1:
            check(np.max(np.abs(gain)) < 1e-10, "Fixed tables have no signal")
            gain[:] = 0
        out.append((len(subset), sum(counts), labeled(hist, fixed), gain))
    return out


def analyze(dest):
    data = load(rule="dual")
    details, results = [], []
    # analysis dimensions: library, quality, total restriction, region, version
    values = np.zeros((2, 2, 2, len(data), 2, 2))
    informative = np.zeros(values.shape[:-1], bool)
    for j, (w, forecast) in enumerate(zip(data, predictions(data), strict=True)):
        core = [i for i, s in enumerate(w.sites) if s.core]
        common = np.sqrt(forecast[0] * forecast[1])
        for lib, v, tight in product(range(2), repeat=3):
            hist = [0] * 16
            for f in w.fragments:
                if f.lib != lib or f.version != v or (tight and not f.tight):
                    continue
                word = "".join(f.calls[i] for i in core)
                check(len(word) == 4 and set(word) <= set("oP"), "Missing call")
                hist[int(word.replace("P", "1").replace("o", "0"), 2)] += 1
            weights = np.stack([forecast[v], common])
            for fixed, (n, m, copies, gain) in enumerate(score(hist, weights)):
                ix = lib, tight, fixed, j, v
                values[ix] = gain
                informative[ix] = n > 1
                details.append(
                    [
                        w.k,
                        LIBS[lib],
                        VERSIONS[v],
                        "tight" if tight else "primary",
                        "pairs_totals" if fixed else "pairs",
                        sum(hist),
                        n,
                        m,
                        copies,
                        *map(compact, gain),
                    ]
                )
    boot = np.random.default_rng(4021).integers(len(data), size=(10000, len(data)))
    for lib, tight, fixed in product(range(2), repeat=3):
        flags = informative[lib, tight, fixed]
        x = values[lib, tight, fixed].sum(axis=1)
        y = np.column_stack([x, x[:, 0] - x[:, 1]])
        lo, hi = np.quantile(y[boot].mean(axis=1), [0.025, 0.975], axis=0)
        for k, name in enumerate(
            ("matched_vs_pairs", "shared_vs_pairs", "matched_vs_shared")
        ):
            results.append(
                [
                    LIBS[lib],
                    "tight" if tight else "primary",
                    "pairs_totals" if fixed else "pairs",
                    name,
                    len(data),
                    int(flags.any(axis=1).sum()),
                    flags.size,
                    int(flags.sum()),
                    int(sum(y[:, k] > 1e-10)),
                    int(sum(y[:, k] < -1e-10)),
                    compact(y[:, k].mean()),
                    compact(lo[k]),
                    compact(hi[k]),
                ]
            )
    write_csv(
        dest / "beyond_groups.csv",
        "locus library version filter fixed n histograms assignments same_histogram_copies matched_gain shared_gain",
        details,
    )
    write_csv(
        dest / "beyond.csv",
        "library filter fixed comparison loci informative_loci strata informative_strata wins losses mean_gain lower upper",
        results,
    )
