"""Known artificial effects. No biological samples or model inference are generated."""

from collections import Counter

import numpy as np
from pairs import scan

REPS = 1024
SITES = 64


def masks(observed, rng, reps):
    """Coverage only. Choose a window uniformly then two distinct assay positions."""
    windows = [observed[key][0] for key in sorted(observed)]
    both = []
    for w in rng.integers(len(windows), size=reps):
        reads = windows[w]
        cols = rng.choice(reads.shape[1], 2, replace=False)
        rows = rng.integers(len(reads), size=128)
        both.append((reads[rows[:, None], cols] >= 0).all(1))
    return np.array(both)


def artificial(rng, kind, effect, redraw, positions, n=192, width=SITES):
    """Draw Bernoulli calls. For a switch, equalize two formerly unequal bits."""
    i, j = positions
    if (
        not 0 <= i < j < width
        or kind not in ("switch", "marginal")
        or not (0 <= effect <= 0.5 and 0 <= redraw <= 1)
    ):
        raise ValueError("Invalid artificial setting")
    x = rng.integers(2, size=(n, width), dtype=np.int8)
    independent = rng.integers(2, size=(n, width), dtype=np.int8)
    if kind == "marginal":
        x[:, j] = rng.random(n) < 0.8
        independent[:, j] = rng.random(n) < 0.8
    y = np.where((rng.random(n) < redraw)[:, None], independent, x)
    if kind == "switch":
        move = (y[:, i] != y[:, j]) & (rng.random(n) < 2 * effect)
        choose = rng.random(n) < 0.5
        y[move & choose, i] ^= 1
        y[move & ~choose, j] ^= 1
    else:
        # First site's protection probability rises from .5 to .8 independently
        # of site j. Agreement rises from .5 to .68 at odds ratio one.
        y[(y[:, i] == 0) & (rng.random(n) < 0.6), i] = 1
    return x, y


def results(observed, reps=REPS):
    rng = np.random.default_rng(679120)
    support = masks(observed, rng, reps)
    ij = np.triu_indices(SITES, 1)
    trials = rng.integers(len(ij[0]), size=reps)
    for code, (kind, effect) in enumerate(
        [
            ("switch", 0),
            ("switch", 0.1),
            ("switch", 0.2),
            ("switch", 0.4),
            ("marginal", 0.18),
        ]
    ):
        for redraw in (0, 0.1, 1):
            # Common base variates across the switch conditions.
            g = np.random.default_rng(614912 + int(code == 4))
            stats = Counter()
            for at, mask in zip(trials, support, strict=True):
                i, j = ij[0][at], ij[1][at]
                x, y = artificial(g, kind, effect, redraw, (i, j))
                f = scan(x[:64], y[:64], ij)
                v = scan(x[64:], y[64:], ij)
                best = f.best()
                chosen = best == at
                sign = 1 if f.same[best] >= 0 else -1
                two = v.hits(False)
                hits = v.hits()
                first = f.hits()
                stats["top_true"] += int(chosen)
                stats["keep_sites"] += int(not f.quiet)
                stats["keep_combined"] += int(
                    not f.quiet or 10 * max(abs(f.same)) >= 64
                )
                stats["keep_mean"] += int(not f.small_mean)
                stats["agreement"] += int(v.same[at] * 10 >= v.n)
                stats["known_two"] += int(two[at] > 0)
                stats["known_whole"] += int(hits[at] > 0)
                stats["known_repeat"] += int(hits[at] > 0 and first[at] > 0)
                stats["found"] += int(chosen and hits[best] > 0 and sign == 1)
                stats["found_repeat"] += int(
                    chosen and hits[best] > 0 and first[best] > 0
                )
                stats["chosen_whole"] += int(hits[best] == sign)
                stats["any_repeat"] += int(np.any((first != 0) & (first == hits)))
                # Apply the same missing sites to both versions, independent of
                # the simulated calls. Bounds allow any completion on each side.
                r = x[64:][mask]
                s = y[64:][mask]
                n = len(r)
                agreement = int((s[:, i] == s[:, j]).sum() - (r[:, i] == r[:, j]).sum())
                stats["measured_ge_20"] += int(n >= 20)
                stats["masked_agreement"] += int(n >= 20 and 10 * agreement >= n)
                stats["forced_agreement"] += int(10 * (agreement - (128 - n)) >= 128)
            yield dict(
                kind=kind,
                effect=effect,
                redraw=redraw,
                reps=reps,
                positions=SITES,
                mean_complete=support.sum(1).mean(),
                **stats,
            )
