"""Replay a four-position benchmark on actual B6 and CAST fragments.

This is separate from the long-stretch networks. Only the inputs for the
earlier restricted four-position query are relevant to this score.
"""

from itertools import product
import numpy as np

from records_io import INPUT, LIBS, VERSIONS, check, read_csv, write_csv

BITS = np.array(list(product((0, 1), repeat=4)), dtype=float)
PATTERNS = [f"p{i:04b}" for i in range(16)]
CONTROLS = ("chance", "independent", "match_site_means")
SEED = 819
DRAWS = 10000


def probability(values):
    p = np.array(values, dtype=float)
    check(
        p.shape == (16,) and np.all(p > 0) and abs(p.sum() - 1) <= 1e-10,
        "Expected a positive probability for each four-site pattern",
    )
    return p / p.sum()


def matched(a, b):
    """Fit b's four means with a's log-linear interactions by iterative proportional fitting."""
    q = probability(a)
    target = probability(b) @ BITS
    for _ in range(1000):
        for j, t in enumerate(target):
            mask = BITS[:, j] == 1
            q[mask] *= t / q[mask].sum()
            q[~mask] *= (1 - t) / q[~mask].sum()
        if np.max(np.abs(q @ BITS - target)) < 1e-12:
            return probability(q)
    raise ValueError("Site-frequency matching failed to converge")


def independent(p):
    means = probability(p) @ BITS
    return probability(np.where(BITS == 1, means, 1 - means).prod(axis=1))


def log_score(a, b):
    """Log probability of assigning each possible ordered pair correctly, relative to chance."""
    ratio = np.log(probability(b)) - np.log(probability(a))
    return np.log(2.0) - np.logaddexp(0.0, ratio[:, None] - ratio[None, :])


def contrasts(a, b):
    joint = log_score(a, b)
    return np.stack(
        [
            joint,
            joint - log_score(independent(a), independent(b)),
            joint - log_score(a, matched(a, b)),
        ]
    )


def measured(locus):
    """Return counts per primary library, version and four-call pattern."""
    core = [i for i, s in enumerate(locus.sites) if s.core]
    check(len(core) == 4, "Expected the four pilot sites")
    counts = np.zeros((2, 2, 16), dtype=int)
    for f in locus.fragments:
        if f.lib >= 2:
            continue
        calls = "".join(f.calls[i] for i in core)
        check(set(calls) <= {"P", "o"}, "Incomplete pilot pattern")
        ix = int(calls.replace("P", "1").replace("o", "0"), 2)
        counts[f.lib, f.version, ix] += 1
    check(counts.sum(axis=2).min() >= 3, "Below the original pilot depth")
    return counts


def predictions(loci):
    by_id = {}
    for row in read_csv(INPUT / "pilot.csv.gz"):
        key = (int(row["locus"]), row["version"])
        check(key not in by_id, "Duplicate pilot forecast")
        by_id[key] = row
    output = []
    for w in loci:
        forecasts = []
        for allele in VERSIONS:
            r = by_id.pop((w.k, allele))
            check(
                int(r["chr"]) == w.chrom
                and w.chrom in (1, 3, 6)
                and int(r["tag0"]) == w.tag0
                and [int(i) for i in r["offsets"].split("|")]
                == [s.pos for s in w.sites if s.core],
                "Forecast and measurement sites differ",
            )
            forecasts.append(probability([r[c] for c in PATTERNS]))
        output.append(forecasts)
    check(not by_id, "Unmatched pilot forecasts")
    return output


def scores(counts, a, b):
    freqs = counts / counts.sum(axis=2, keepdims=True)
    diff = contrasts(a, b)
    return np.stack([x @ diff @ y for x, y in freqs])


def summarize(gains, seed=SEED):
    check(
        gains.ndim == 3 and gains.shape[1:] == (2, len(CONTROLS)),
        "Bad score dimensions",
    )
    # Each bootstrap row draws whole regions. Both libraries and all contrasts
    # stay together, so overlapping read pairs never become independent units.
    n = len(gains)
    per_region = gains.mean(axis=1)
    take = np.random.default_rng(seed).integers(n, size=(DRAWS, n))
    lo, hi = np.quantile(per_region[take].mean(axis=1), [0.025, 0.975], axis=0)
    for j, comparator in enumerate(CONTROLS):
        vals = per_region[:, j]
        yield (
            comparator,
            n,
            int((vals > 0).sum()),
            *[
                f"{v:.9f}"
                for v in (vals.mean(), lo[j], hi[j], *gains[:, :, j].mean(axis=0))
            ],
        )


def analyze(loci, dest):
    # The strict pilot counted only complete four-site calls in the primary libraries.
    gains, rows = [], []
    for w, (a, b) in zip(loci, predictions(loci), strict=True):
        count = measured(w)
        diff = scores(count, a, b)
        gains.append(diff)
        for lib in range(2):
            rows.append(
                (
                    w.k,
                    LIBS[lib],
                    *count[lib].sum(axis=1),
                    *[f"{v:.9f}" for v in diff[lib]],
                )
            )
    check(
        len(loci) == 66 and sum(int(r[2]) + int(r[3]) for r in rows) == 2645,
        "Wrong pilot membership",
    )
    write_csv(
        dest / "pilot_libraries.csv",
        "locus library n_B6 n_CAST " + " ".join(CONTROLS),
        rows,
    )
    write_csv(
        dest / "pilot.csv",
        "against regions positive gain lower upper " + " ".join(LIBS[:2]),
        summarize(np.array(gains)),
    )
