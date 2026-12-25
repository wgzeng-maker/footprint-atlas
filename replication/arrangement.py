"""Compare real four-site arrangements at fixed positions and fixed molecule totals."""

from __future__ import annotations

import math
from functools import lru_cache
from itertools import product
from collections import Counter
import numpy as np

from screen import LIBS, load, check, write_csv
from records_io import VERSIONS
from pilot import predictions

WORDS = tuple(product((0, 1), repeat=4))
BY_ROW = tuple(
    tuple(i for i, word in enumerate(WORDS) if sum(word) == n) for n in range(5)
)
LENGTHS = (0, 5, 10, 20, 40, 80, 160, 320)
COMPARATORS = ("uniform", "distance", "shared", "swapped")


def spatial(pos, length):
    """Symmetric spatial Markov chain, in base pairs. The start is a fair bit."""
    if len(pos) != 4 or any(x >= y for x, y in zip(pos, pos[1:])) or length < 0:
        raise ValueError("Expected four increasing positions and a nonnegative length")
    if length == 0:
        return np.repeat(1 / 16, 16)
    same = [(1 + math.exp(-(y - x) / length)) / 2 for x, y in zip(pos, pos[1:])]
    return np.array(
        [
            0.5 * math.prod(p if x == y else 1 - p for p, x, y in zip(same, w, w[1:]))
            for w in WORDS
        ]
    )


def arrangements(sizes, columns, log_weights):
    """Return the log normalizer and exact count for fixed margins.

    Each path visits one admissible pattern per labeled molecule. Equal row
    totals do not make the molecules indistinguishable. The remaining
    column counts are sufficient to reuse the entire suffix calculation.
    """
    if (
        len(columns) != 4
        or any(k < 0 or k > 4 for k in sizes)
        or sum(columns) != sum(sizes)
    ):
        raise ValueError("Inconsistent margins")
    if len(sizes) > 300:
        raise ValueError("This exact four-site routine is intended for small groups")
    zero = np.zeros(len(log_weights))

    @lru_cache(None)
    def suffix(row, remaining):
        left = len(sizes) - row
        if any(n < 0 or n > left for n in remaining):
            return 0, None
        if left == 0:
            return 1, zero
        total = 0
        result = None
        for code in BY_ROW[sizes[row]]:
            next_state = tuple(n - x for n, x in zip(remaining, WORDS[code]))
            m, z = suffix(row + 1, next_state)
            if m:
                total += m
                term = z + log_weights[:, code]
                result = term if result is None else np.logaddexp(result, term)
        return total, result

    ans = suffix(0, tuple(columns))
    suffix.cache_clear()
    if ans[0] == 0:
        raise ValueError("No matrix has these margins")
    return ans


def conditional_score(indices, weights):
    """A score for each positive forecast table under exactly the same compression."""
    w = np.atleast_2d(np.asarray(weights, dtype=float))
    if w.shape[1] != 16 or not np.isfinite(w).all() or not (w > 0).all():
        raise ValueError("Use 16 positive weights per forecast")
    if any(type(i) is not int or i not in range(16) for i in indices):
        raise ValueError("Use four-bit patterns in binary order")
    # Rows with no variation cancel from every conditional log score.
    movable = sorted(i for i in indices if i not in (0, 15))
    cols = tuple(sum(WORDS[i][j] for i in movable) for j in range(4))
    sizes = tuple(sorted(sum(WORDS[i]) for i in movable))
    log_w = np.log(w)
    options, log_z = arrangements(sizes, cols, log_w)
    if options == 1:
        return options, np.zeros(len(log_w))
    scores = log_w[:, movable].sum(axis=1) - log_z
    check((scores <= 1e-10).all(), "Invalid conditional probability")
    return options, scores


def same_histogram_copies(indices):
    """Count labeled assignments with exactly the observed pattern counts.

    Only rows with the same total can trade places. Repeated identical
    patterns do not generate additional assignments when permuted.
    """

    def permutations(values):
        return math.prod(math.factorial(n) for n in Counter(values).values())

    return permutations(i.bit_count() for i in indices) // permutations(indices)


def groups(data, forecasts):
    out = []
    for w, probs in zip(data, forecasts, strict=True):
        core = [j for j, s in enumerate(w.sites) if s.core]
        pos = [w.sites[j].pos for j in core]
        chain = [spatial(pos, x) for x in LENGTHS]
        common = np.sqrt(probs[0] * probs[1])
        for lib in range(2):
            for version in range(2):
                weights = np.stack([*chain, probs[version], common, probs[1 - version]])
                fragments = [
                    f for f in w.fragments if f.version == version and f.lib == lib
                ]
                for strict in (False, True):
                    ids = []
                    for f in fragments:
                        if strict and not f.tight:
                            continue
                        pattern = "".join(f.calls[j] for j in core)
                        if len(pattern) != 4 or set(pattern) - {"P", "o"}:
                            raise ValueError("Missing pilot call")
                        ids.append(int(pattern.replace("P", "1").replace("o", "0"), 2))
                    n, scores = conditional_score(ids, weights)
                    check(
                        abs(scores[0] + math.log(n)) < 1e-10,
                        "Uniform reference disagrees with enumeration",
                    )
                    copies = same_histogram_copies(ids)
                    check(n >= copies, "Missing assignments within one histogram")
                    if n == copies:
                        check(
                            np.allclose(scores, -math.log(n), atol=1e-10, rtol=0),
                            "Row permutations cannot distinguish forecasts",
                        )
                    out.append((w.k, lib, version, strict, len(ids), n, copies, scores))
    return out


def compact(n):
    return f"{n:.9f}"


def compare(records, dest):
    loci = sorted({r[0] for r in records})
    index = {k: i for i, k in enumerate(loci)}
    boot = np.random.default_rng(4021).integers(len(loci), size=(10000, len(loci)))
    summary, local, sweep = [], [], []
    for train in (0, 1):
        training = np.stack([r[-1] for r in records if r[1] == train and not r[3]])
        fit = training[:, : len(LENGTHS)].sum(axis=0)
        length = int(fit.argmax())
        for j, L in enumerate(LENGTHS):
            sweep.append((LIBS[train], L, compact(fit[j]), int(j == length)))
        for tight in (False, True):
            counts = Counter()
            held = np.zeros((len(loci), len(LENGTHS) + 3))
            available = set()
            for k, lib, v, s, n, options, copies, vals in records:
                if lib == train or s != tight:
                    continue
                counts.update(
                    total=n,
                    strata=1,
                    free=int(options > copies),
                    free_rows=n * int(options > copies),
                )
                if options > copies:
                    available.add(k)
                held[index[k]] += vals
            comp = held[:, [-3]] - held[:, [0, length, -2, -1]]
            lo, hi = np.quantile(comp[boot].mean(axis=1), [0.025, 0.975], axis=0)
            common = [
                LIBS[train],
                LIBS[1 - train],
                "tight" if tight else "primary",
                LENGTHS[length],
            ]
            for j, key in enumerate(COMPARATORS):
                col = comp[:, j]
                summary.append(
                    (
                        *common,
                        key,
                        len(loci),
                        len(available),
                        counts["total"],
                        counts["strata"],
                        counts["free"],
                        counts["free_rows"],
                        int(sum(col > 1e-12)),
                        int(sum(col < -1e-12)),
                        *map(
                            compact,
                            (
                                col.sum(),
                                col.mean(),
                                lo[j],
                                hi[j],
                                col.sum() - max(col),
                                col.sum() - min(col),
                            ),
                        ),
                    )
                )
            for k, v in zip(loci, comp, strict=True):
                local.append((*common, k, int(k in available), *map(compact, v)))
    write_csv(
        dest / "shape.csv",
        "train test filter length against loci informative_loci fragments strata informative_strata fragments_in_informative_strata wins losses total_gain mean_gain lower upper omit_best omit_worst",
        summary,
    )
    write_csv(
        dest / "shape_loci.csv",
        "train test filter length locus informative " + " ".join(COMPARATORS),
        local,
    )
    write_csv(dest / "lengths.csv", "train length log_score chosen", sweep)


def analyze(dest):
    data = load(rule="dual")
    records = groups(data, predictions(data))
    rows = [
        (
            k,
            LIBS[lib],
            VERSIONS[version],
            "tight" if strict else "primary",
            n,
            options,
            copies,
            *map(compact, scores),
        )
        for k, lib, version, strict, n, options, copies, scores in records
    ]
    write_csv(
        dest / "shape_groups.csv",
        "locus library version filter n arrangements same_histogram_copies "
        + " ".join(f"distance_{x}" for x in LENGTHS)
        + " model shared swapped",
        rows,
    )
    compare(records, dest)
