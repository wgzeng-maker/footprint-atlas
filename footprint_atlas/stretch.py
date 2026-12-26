"""Leave out all alternatives at one DNA base before learning response directions."""

from dataclasses import dataclass
import numpy as np
from . import directions as d
from .core import check


def off_diagonal(q):
    """Mean across distinct seed blocks. First two dimensions index blocks."""
    n = len(q)
    check(n > 1 and q.shape[1] == n, "Expected matching seed blocks")
    return (q.sum(axis=(0, 1)) - q.trace(axis1=0, axis2=1)) / (n * (n - 1))


def balance(base, side):
    """Give the two intervals equal mass, then weight their base positions equally."""
    check(
        len(base) == len(side) > 0 and set(side).issubset({0, 1}),
        "Invalid stretch labels",
    )
    _, index, count = np.unique(base, return_inverse=True, return_counts=True)
    w = 1.0 / count[index]
    for s in np.unique(side):
        keep = side == s
        w[keep] /= w[keep].sum()
    return w / w.sum()


def basis(k, w, rank=1):
    """Orthonormal principal directions expressed in training response coordinates.

    If D has one response per row and K=D D', return A so the rows of
    A D are orthonormal in feature space. Do not split an eigenvalue tie.
    """
    root = np.sqrt(w)
    val, u = np.linalg.eigh(root[:, None] * k * root[None, :])
    val, u = val[::-1], u[:, ::-1]
    tol = max(1e-14, 1e-12 * val[0])
    use = min(rank, int((val > tol).sum()))
    while use and use < len(val) and val[use - 1] - val[use] <= tol:
        use -= 1
    return (u[:, :use].T * root) / np.sqrt(val[:use, None])


def project(a, cross):
    """Unbiased squared alignment, using different later blocks for the two factors."""
    # cross is training versions by test blocks by targets
    scores = (a @ cross.reshape(len(cross), -1)).reshape(len(a), *cross.shape[1:])
    b = cross.shape[1]
    check(b > 1, "At least two check blocks needed")
    return ((scores.sum(1) ** 2).sum(0) - (scores**2).sum((0, 1))) / (b * (b - 1))


def choice(diff):
    """1 for right, 0 for left, half for a numerical tie."""
    return (1.0 + np.where(abs(diff) < 1e-13, 0, np.sign(diff))) * 0.5


def threshold(x, label, w, y):
    """Fit one magnitude threshold with orientation, average all tied optimum rules."""
    # Center-symmetric minimum information for a constant or tied baseline.
    vals = np.unique(np.round(x, 13))
    cuts = (vals[:-1] + vals[1:]) * 0.5
    if not len(cuts):
        return np.full(len(y), 0.5)
    correct = 2 * label - 1
    score = ((choice(x[:, None] - cuts) - 0.5) * correct[:, None] * w[:, None]).sum(0)
    best = np.abs(score).max()
    if best < 1e-13:
        return np.full(len(y), 0.5)
    winners = abs(score) >= best - 1e-13
    return 0.5 + (
        (choice(y[:, None] - cuts[winners]) - 0.5) * np.sign(score[winners])
    ).mean(1)


@dataclass
class Moments:
    """One family of read features, expressed entirely as inner products."""

    gram: np.ndarray  # training draw means, versions by versions
    train: np.ndarray  # early strength for each version
    cross: np.ndarray  # training versions by later blocks by held versions
    test: np.ndarray  # held strength
    indices: np.ndarray  # target column to global version


def moments(raw):
    """One view, rows 1-64 early, 65-192 held."""
    g = d.responses(raw)
    early = g[:4, :4]
    later = g[4:, 4:]
    return Moments(
        early.mean((0, 1)),
        np.diag(off_diagonal(early)),
        g[:4, 4:].mean(0).transpose(1, 0, 2),
        np.diag(off_diagonal(later)),
        np.arange(g.shape[-1]),
    )


def label_score(y, truth):
    return np.where(truth == 1, y, 1 - y)


def learn(m, base, side, change):
    """Test on data at each held base. Do not center on unobserved alternatives."""
    check(len(base) == len(side) == len(change) == len(m.train), "Design length")
    check(
        set(side) == {0, 1} and all(len(set(base[side == i])) >= 2 for i in (0, 1)),
        "Need at least two tested bases per interval",
    )
    check(
        len(set(zip(base, side, strict=True))) == len(set(base)),
        "One interval per base",
    )
    check(len(m.indices) == len(m.test) == m.cross.shape[2], "Check alignment targets")
    out = {"signal": m.test}
    keys = [
        "same",
        "other",
        "pooled",
        "both",
        "correct",
        "early_half",
        "late_half",
        "magnitude",
        "substitution",
    ]
    for name in keys:
        out[name] = np.full(len(m.indices), np.nan)
    for position in np.unique(base[m.indices]):
        targets = base[m.indices] == position
        truth = side[m.indices[targets]]
        fit = base != position
        labels = side[fit]
        w = balance(base[fit], labels)
        for use, name, rank in [
            (fit, "pooled", 1),
            (fit, "both", 2),
            (fit & (side == 0), "left", 1),
            (fit & (side == 1), "right", 1),
        ]:
            groups = balance(base[use], side[use])
            a = basis(m.gram[np.ix_(use, use)], groups, rank)
            c = m.cross[use][:, :, targets]
            if name in ("pooled", "both"):
                out[name][targets] = project(a, c)
            else:
                cut = c.shape[1] // 2
                vals = np.stack(
                    [project(a, c), project(a, c[:, :cut]), project(a, c[:, cut:])]
                )
                if name == "left":
                    left = vals
                else:
                    right = vals
        out["same"][targets] = np.where(truth == 0, left[0], right[0])
        out["other"][targets] = np.where(truth == 1, left[0], right[0])
        for key, value in zip(
            ("correct", "early_half", "late_half"), choice(right - left), strict=True
        ):
            out[key][targets] = label_score(value, truth)
        y = threshold(m.train[fit], labels, w, m.test[targets])
        out["magnitude"][targets] = label_score(y, truth)
        same = change[fit, None] == change[m.indices[targets]][None, :]
        pred = choice((same * ((2 * labels - 1) * w)[:, None]).sum(0))
        out["substitution"][targets] = label_score(pred, truth)
    check(
        all(np.isfinite(col).all() for col in out.values()),
        "Non-finite held prediction",
    )
    return out


def subsamples(raw, side):
    """Every WT + two-edit contrast. Never choose versions by their responses."""
    n = len(side)
    i, j = np.triu_indices(n, 1)
    triples = np.column_stack((np.zeros(len(i), int), i + 1, j + 1))

    def pick(arr):
        return d.center(arr[triples[:, :, None], triples[:, None, :]])

    train = pick(raw[0, :4, :4].mean((0, 1)))
    val, u = np.linalg.eigh(train)
    top = u[:, :, -1]
    tie = val[:, -1] - val[:, -2] <= np.maximum(1e-14, 1e-12 * val[:, -1])
    top[tie] = 0.0
    for view, g in zip(d.VIEWS, raw, strict=True):
        check_gram = pick(off_diagonal(g[4:, 4:]))
        signal = check_gram.trace(axis1=1, axis2=2)
        along = np.einsum("ri,rij,rj->r", top, check_gram, top)
        groups = {"all": np.ones(len(i), bool)}
        if set(side) == {0, 1}:
            groups.update(same=side[i] == side[j], different=side[i] != side[j])
        for label, use in groups.items():
            yield dict(
                view=view,
                edits=label,
                triples=int(use.sum()),
                signal=float(signal[use].mean() * 1e4),
                one=float(along[use].mean() * 1e4),
            )
