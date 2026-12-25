"""How much spatial detail does a forecast need at four positions?"""

from itertools import product, combinations
import math
import numpy as np
from arrangement import LENGTHS, WORDS, conditional_score, predictions, spatial
from screen import check, write_csv, LIBS, load

BASE = (0.5, 0.3, 0.7, 0.1, 0.9)
ERROR = (0.0, 0.05, 0.1, 0.15, 0.2)
GRID = tuple(product(LENGTHS, BASE, ERROR))
PAIRS = tuple(combinations(range(4), 2))
BITS = np.array(WORDS, dtype=int)
HAMMING = (BITS[:, None] != BITS).sum(axis=2)
OBSERVE = np.array([e**HAMMING * (1 - e) ** (4 - HAMMING) for e in ERROR])
CODE = np.stack([2 * BITS[:, i] + BITS[:, j] for i, j in PAIRS])
BONUS = tuple(product(LENGTHS, (0.25, 0.5, 1, 1.5, 2, 3, 4, 6), (0, 0.25, 0.5, 1)))
TESTS = (
    "spatial",
    "other_chromosomes",
    "adjacent",
    "pairwise",
    "expanded",
    "expanded_other_chromosomes",
    "pairwise_vs_expanded",
)


def six_distances(pos):
    """Matching calls get a bonus at every pair, including non-neighbors."""
    lengths, strength, fraction = np.array(BONUS).T
    gaps = np.array([pos[j] - pos[i] for i, j in PAIRS])
    near = np.array([j == i + 1 for i, j in PAIRS])
    factor = np.where(near[None, :], 1, fraction[:, None])
    decay = np.exp(-gaps / np.maximum(1, lengths[:, None]))
    matches = (CODE == 0) | (CODE == 3)
    value = ((strength * (lengths > 0))[:, None] * factor * decay) @ matches
    out = np.exp(value - value.max(axis=1, keepdims=True))
    return out / out.sum(axis=1, keepdims=True)


def distance_grid(pos):
    """P(observed word) for every point on the parameter grid, summing out hidden states."""
    start = np.asarray(BASE)[:, None]
    hidden = np.where(BITS[None, :, 0], start, 1 - start)[None, :, :]
    for j, (a, b) in enumerate(zip(pos, pos[1:])):
        keep = np.array([math.exp(-(b - a) / x) if x else 0 for x in LENGTHS])[
            :, None, None
        ]
        q = keep * BITS[None, None, :, j] + (1 - keep) * start
        hidden = hidden * np.where(BITS[None, :, j + 1], q, 1 - q)
    out = np.einsum("lph,eht->lpet", hidden, OBSERVE, optimize=False).reshape(-1, 16)
    check(
        np.min(out) > 0 and np.allclose(out.sum(axis=1), 1, atol=1e-12, rtol=0),
        "Invalid distance distribution",
    )
    return out


def margins(p):
    return np.stack([np.bincount(code, weights=p, minlength=4) for code in CODE])


def reduced(p):
    """Adjacent-only Markov approximation, and all-pairs maximum entropy by IPF."""
    p = np.asarray(p, dtype=float)
    check(
        p.shape == (16,) and np.all(p > 0) and abs(p.sum() - 1) < 1e-9,
        "Expected a positive distribution",
    )
    p = p / p.sum()
    f = margins(p)
    chain = np.ones(16)
    for ix in (0, 3, 5):
        chain *= f[ix][CODE[ix]]
    for j in (1, 2):
        chain /= np.bincount(BITS[:, j], weights=p)[BITS[:, j]]
    check(
        np.max(np.abs(margins(chain)[[0, 3, 5]] - f[[0, 3, 5]])) < 1e-10,
        "Neighboring pair tables disagree",
    )
    q = np.repeat(1 / 16, 16)
    for _ in range(4000):
        for code, target in zip(CODE, f, strict=True):
            scale = target / np.bincount(code, weights=q, minlength=4)
            q *= scale[code]
        err = np.max(np.abs(margins(q) - f))
        if err < 1e-11:
            return chain, q
    raise ValueError("Pairwise fit did not converge")


def score_all(data):
    # Per-region table dimension: library x quality filter x candidate.
    scores = np.zeros((len(data), 2, 2, len(GRID) + len(BONUS) + 3))
    for j, (locus, forecasts) in enumerate(zip(data, predictions(data), strict=True)):
        core = [i for i, s in enumerate(locus.sites) if s.core]
        pos = [locus.sites[i].pos for i in core]
        baseline = distance_grid(pos)
        for length in LENGTHS:
            check(
                np.allclose(
                    baseline[GRID.index((length, 0.5, 0))], spatial(pos, length)
                ),
                "The simple chain must be a member of the larger family",
            )
        baseline = np.vstack((baseline, six_distances(pos)))
        for v, p in enumerate(forecasts):
            weights = np.vstack([baseline, p, *reduced(p)])
            for lib, strict in product(range(2), repeat=2):
                patterns = [
                    sum(2 ** (3 - k) for k, i in enumerate(core) if f.calls[i] == "P")
                    for f in locus.fragments
                    if f.version == v and f.lib == lib and (not strict or f.tight)
                ]
                _, vals = conditional_score(patterns, weights)
                scores[j, lib, strict] += vals
    return scores


def select(training, expanded=False):
    # Roundoff at tied independence models must not affect selection order.
    sums = training[:, : len(GRID) + (len(BONUS) if expanded else 0)].sum(axis=0)
    return int(np.flatnonzero(sums >= sums.max() - 1e-10)[0])


def val(x):
    return f"{x:.8f}"


def report(data, scores, dest):
    chromosomes = np.array([w.chrom for w in data])
    draws = np.random.default_rng(4021).integers(len(data), size=(10000, len(data)))
    results, chosen, regions, extended = [], [], [], []
    for train in (0, 1):
        source = scores[:, train, 0]
        global_index = select(source)
        local_index = np.array([select(source[chromosomes != c]) for c in chromosomes])
        all_index = select(source, True)
        all_local = np.array(
            [select(source[chromosomes != c], True) for c in chromosomes]
        )
        for c in [*sorted(set(chromosomes)), "all"]:
            idx = all_index if c == "all" else select(source[chromosomes != c], True)
            if idx < len(GRID):
                row = ["hidden", *GRID[idx], "", ""]
            else:
                length, bonus, fraction = BONUS[idx - len(GRID)]
                row = ["bonus", length, "", "", bonus, fraction]
            extended.append((LIBS[train], c, *row))
        for c in sorted(set(chromosomes)):
            chosen.append([LIBS[train], c, *GRID[select(source[chromosomes != c])]])
        chosen.append([LIBS[train], "all", *GRID[global_index]])
        for strict in (0, 1):
            validation = scores[:, 1 - train, strict]
            candidates = np.column_stack(
                [
                    validation[:, global_index],
                    validation[np.arange(len(data)), local_index],
                    validation[:, -2:],
                    validation[:, all_index],
                    validation[np.arange(len(data)), all_local],
                ]
            )
            contrasts = validation[:, [-3]] - candidates
            contrasts = np.column_stack(
                [contrasts, validation[:, -1] - validation[:, all_index]]
            )
            lo, hi = np.quantile(contrasts[draws].mean(axis=1), [0.025, 0.975], axis=0)
            settings = [LIBS[train], LIBS[1 - train], "tight" if strict else "primary"]
            for j, c in enumerate(TESTS):
                col = contrasts[:, j]
                results.append(
                    [
                        *settings,
                        c,
                        len(data),
                        int(sum(col > 1e-9)),
                        int(sum(col < -1e-9)),
                        *map(
                            val,
                            [
                                col.sum(),
                                col.mean(),
                                lo[j],
                                hi[j],
                                col.sum() - max(col),
                                col.sum() - min(col),
                            ],
                        ),
                    ]
                )
            for j, w in enumerate(data):
                regions.append(
                    [
                        *settings,
                        w.k,
                        w.chrom,
                        val(validation[j, -3]),
                        *map(val, contrasts[j]),
                    ]
                )
    write_csv(
        dest / "challenge.csv",
        "train test filter against loci wins losses total_gain mean_gain lower upper omit_best omit_worst",
        results,
    )
    write_csv(
        dest / "challenge_loci.csv",
        "train test filter locus chr model_score " + " ".join(TESTS),
        regions,
    )
    write_csv(
        dest / "distance_fit.csv", "train held_chromosome length protected flip", chosen
    )
    write_csv(
        dest / "expanded_fit.csv",
        "train held_chromosome family length protected flip bonus fraction",
        extended,
    )


def analyze(dest):
    data = load(rule="dual")
    report(data, score_all(data), dest)
