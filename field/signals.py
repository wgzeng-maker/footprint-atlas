"""Rank from pilot molecules and check on disjoint molecules in two orientations."""

from dataclasses import dataclass

import numpy as np

METHODS = ("sites", "pairs", "window", "peak_site", "peak_pair")
OUTCOMES = ("agreement", "protection", "excess", "far_agreement")


def check(ok, description):
    if not ok:
        raise ValueError(description)


@dataclass(frozen=True)
class Split:
    pilot: tuple
    forward: tuple
    reverse: tuple


def divide(versions, orientation, keys, *, last=False, pilot=8, minimum=8):
    """Return row indices by allele. Never inspect accessible/protected outcomes."""
    n = len(keys)
    keys = np.asarray(keys)
    check(keys.shape == (n,) and len(set(keys)) == n, "Repeated molecule")
    check(pilot >= 1 and minimum >= 2, "Not enough rows per group")
    for a in versions, orientation:
        check(a.shape == (n,) and np.isin(a, (0, 1)).all(), "Unrecognized group")
    p, left = [], [[], []]
    for version in (0, 1):
        chosen = []
        for direction in (0, 1):
            where = np.flatnonzero((versions == version) & (orientation == direction))
            if len(where) < pilot + minimum:
                return None
            order = where[keys[where].argsort()]
            if last:
                order = order[::-1]
            chosen.extend(order[:pilot])
            left[direction].append(order[pilot:])
        p.append(np.array(chosen, dtype=int))
    return Split(tuple(p), tuple(left[0]), tuple(left[1]))


def effects(a, b, *, covariance=False):
    """Allele differences in protection, pair agreement and excess agreement."""
    data = []
    for arr in (a, b):
        check(
            arr.ndim == 2 and len(arr) >= 2 and arr.shape[1] >= 2,
            "Need two sites and rows",
        )
        check(np.isin(arr, (0, 1)).all(), "Incomplete measurements")
        signs = arr * 2.0 - 1
        marginal = signs.mean(axis=0)
        cross = (signs.T @ signs) / len(arr)
        values = [marginal, cross]
        if covariance:
            values.append(
                (cross - np.outer(marginal, marginal)) * len(arr) / (len(arr) - 1)
            )
        data.append(values)
    check(a.shape[1] == b.shape[1], "Different positions")
    i, j = np.triu_indices(a.shape[1], 1)
    return tuple(
        (v - u) / 2 if u.ndim == 1 else (v[i, j] - u[i, j]) / 2
        for u, v in zip(*data, strict=True)
    )


def pilot_scores(a, b):
    site, agreement = effects(a, b)
    return dict(
        sites=abs(site).mean(),
        pairs=abs(agreement).mean(),
        window=abs(site.mean()),
        peak_site=abs(site).max(),
        peak_pair=abs(agreement).max(),
    )


def held_scores(pos, forward, reverse):
    left = effects(*forward, covariance=True)
    right = effects(*reverse, covariance=True)
    i, j = np.triu_indices(len(pos), 1)
    far = pos[j] - pos[i] >= 64
    check(far.any(), "No distant pairs")
    products = [a * b for a, b in zip(left, right, strict=True)]
    return dict(
        agreement=products[1].mean(),
        protection=products[0].mean(),
        excess=products[2].mean(),
        far_agreement=products[1][far].mean(),
        held_pairs=len(i),
        distant_pairs=int(far.sum()),
    )


def recount(forward, reverse):
    """Independent all-pairs check via the number of equal bits on two rows.

    For row r and s, the sum of products of their pair signs over unordered
    sites is ((2 * matching_sites - p)**2 - p)/2. Add signed cross-allele
    terms. The constants cancel across the two differences in agreement.
    """
    p = forward[0].shape[1]
    ans = 0.0
    for i, x in enumerate(forward):
        for j, y in enumerate(reverse):
            # Equal bits computed by a different reduction order to the main method.
            matches = x.astype("i8") @ y.T + (1 - x.astype("i8")) @ (1 - y).T
            scale = 4 * p * (p - 1)
            ans += (-1 if i != j else 1) * (((2 * matches - p) ** 2 - p).mean()) / scale
    return ans


def rate_rows(pos, calls, split, *, minimum_sites=64):
    """Eligibility after the split uses only missingness, never call direction."""
    check(calls.shape[1] == len(pos) and np.all(np.diff(pos) > 0), "Position mismatch")
    check(np.isin(calls, (-1, 0, 1)).all(), "Invalid code")
    idx = np.concatenate(split.pilot + split.forward + split.reverse)
    check(np.array_equal(np.sort(idx), np.arange(len(calls))), "Reads reused or lost")
    pilot = np.all(calls[np.concatenate(split.pilot)] >= 0, axis=0)
    held = np.all(calls >= 0, axis=0)
    audit = dict(pilot_sites=int(pilot.sum()), check_sites=int(held.sum()))
    if pilot.sum() < minimum_sites:
        return dict(audit, status="pilot_sites")
    if held.sum() < minimum_sites:
        return dict(audit, status="check_sites")

    def matrices(rows, mask):
        return tuple(calls[r][:, mask] for r in rows)

    early = pilot_scores(*matrices(split.pilot, pilot))
    f, r = matrices(split.forward, held), matrices(split.reverse, held)
    later = held_scores(pos[held], f, r)
    direct = recount(f, r)
    check(abs(later["agreement"] - direct) < 1e-13, "Independent recount disagrees")
    return dict(audit, **early, **later, status="scored")
