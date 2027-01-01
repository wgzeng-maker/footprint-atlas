"""Find the strongest reversal of which flank the middle position matches."""

from itertools import combinations
from math import comb

import numpy as np


def search(sites, arrays, stages, size, points):
    """All L < M < R with complete calls. Test both signs and require all four margins."""
    complete = np.logical_and.reduce([(z >= 0).all(0) for z in arrays])
    m = int(complete.sum())
    result = dict(tested=comb(m, 3), skipped=comb(len(sites), 3) - comb(m, 3))
    if m < 3:
        return result
    k = np.flatnonzero(complete)
    kept = [sites[t] for t in k]
    ii, jj = np.triu_indices(len(sites), 1)
    ii0, jj0 = np.triu_indices(m, 1)
    complete_pair = complete[ii] & complete[jj]
    small = np.int32 if size < 2**15 else np.int64
    large = small if size < 2**31 else object
    direct = np.zeros((4, m, m), dtype=small)
    product = np.zeros((4, m, m), dtype=large)
    for b, (wt, alt) in enumerate(stages):
        for s, cells in enumerate((wt, alt)):
            # Positive means a left advantage on the edited sequence, and a
            # right advantage on the original. Site-only uses units of 1/n².
            sign = 2 * s - 1
            u, v, y, z = cells[complete_pair].T
            pos = 2 * b + s
            direct[pos, ii0, jj0] = sign * (u + z)
            left = (y + z).astype(large)
            right = (v + z).astype(large)
            product[pos, ii0, jj0] = sign * (
                left * right + (size - left) * (size - right)
            )
    for mode, scores, den in (("pairs", direct, size), ("sites", product, size * size)):
        total = 0
        best = None
        cutoff = (points * den + 99) // 100
        for j in range(1, m - 1):
            # Process one middle position at a time. No cubic tensor is stored.
            a = scores[:, :j, j]
            b = scores[:, j, j + 1 :]
            for sign in (1, -1):
                x, y = (a, b) if sign == 1 else (-a, -b)
                # Cheap necessary condition for all four margins to pass.
                if np.any(x.max(axis=1) - y.min(axis=1) < cutoff):
                    continue
                margin = x[:, :, None] - y[:, None, :]
                score = margin.min(axis=0)
                count = int(np.count_nonzero(score >= cutoff))
                total += count
                if count:
                    i, t = map(int, np.unravel_index(score.argmax(), score.shape))
                    candidate = (
                        -int(score[i, t]),
                        kept[i],
                        kept[j],
                        kept[j + 1 + t],
                        sign,
                    )
                    if best is None or candidate < best:
                        best = candidate
        if best:
            loss, i, j, t, sign = best
            result[mode] = dict(
                sites=[i, j, t], direction=sign, margin=-loss, scale=den, hits=total
            )
    return result


def reference(w, data):
    """Keep original three-position histograms where a readout is suggested."""
    if data is None:
        return
    keys = {
        tuple(r["sides"][a]["sites"])
        for r in w["edits"]
        if r.get("sides")
        for a in ("sites", "pairs")
        if a in r["sides"]
    }
    # Also cover a manual comparison of neighboring columns in the compact map.
    for (i, j), (a, b) in combinations(w["selected"], 2):
        if j == a:
            keys.add((i, j, b))
    if not keys:
        return
    w["trios"] = []
    for coords in sorted(keys):
        cols = np.searchsorted(w["sites"], coords)
        # 0 accessible, 1 protected, 2 missing. Convert before replacing a gap.
        x = data[:, cols].astype(np.int64)
        x[x < 0] = 2
        hist = np.bincount(x @ np.array([9, 3, 1]), minlength=27)
        w["trios"].append([*coords, hist.tolist()])
