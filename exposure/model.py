"""Predefined ranks, a frozen three-count predictor and bounds for incomplete calls."""

from functools import lru_cache
import numpy as np
from activation.extract import require
from expression import regions
from expression.model import logistic
from .recount import SHAPE, MODES

GROUPS = ("down", "gap", "edge", "outer", "total", "core", "far")
SIZES = (7, 13, 14, 26, 53, 3, 9)
ORDER = ("dose", "alpha6", "flavo90", "alpha25", "flavo30", "label15", "label30")
CONTRASTS = {
    "dose": ("dose1000", "dose4"),
    "alpha6": ("alpha_control", "alpha6"),
    "flavo90": ("flavo_control", "flavo90"),
    "alpha25": ("alpha_control", "alpha25"),
    "flavo30": ("flavo_control", "flavo30"),
    "label15": ("label15", "label3"),
    "label30": ("label30", "label3"),
}


def array(cell, dim):
    x = np.fromstring(cell, dtype=np.int64, sep="|")
    require(len(x) == dim and min(x) >= 0, "Invalid histogram")
    return x


@lru_cache(maxsize=1)
def features():
    d, g, e, r = np.indices(SHAPE).reshape(4, -1)
    return dict(down=d, gap=g, edge=e, outer=d + r, total=d + g + e + r)


def unpack(row):
    w = array(row["counts"], np.prod(SHAPE))
    h = {k: np.bincount(col, weights=w) for k, col in features().items()}
    h.update(core=array(row["core"], 4), far=array(row["far"], 10))
    n = int(row["rows"])
    require(
        n > 0
        and all(
            h[k].sum() == n and len(h[k]) == j + 1
            for k, j in zip(GROUPS, SIZES, strict=True)
        ),
        "Read totals",
    )
    return w, h


def midcdf(w):
    require(w.min() >= 0 and w.sum() > 0, "Need observed mass")
    return (np.cumsum(w, dtype=float) - w / 2) / w.sum()


def rank(a, b):
    """P(a>b) plus half of P(a=b). Each entry is a frequency, indexed by score."""
    require(len(a) == len(b) and a.min() >= 0 and a.sum() > 0, "Histogram size")
    return float(a @ midcdf(b) / a.sum())


def avg(w):
    return float(w @ np.arange(len(w)) / w.sum() / (len(w) - 1))


def noise(a, b):
    """Paired first-order noise scale under independent read sampling only.

    Project the rank difference onto each read of one group against the
    empirical distribution of the other. Keep D and G on the same molecule.
    """

    def variance(x, y):
        n = x.sum()
        v = midcdf(y.sum(axis=1))[:, None] - midcdf(y.sum(axis=0))[None, :]
        mean = (x * v).sum() / n
        return float((x * (v - mean) ** 2).sum() / n / (n - 1))

    require(a.sum() > 1 and b.sum() > 1, "Need at least two rows")
    return float(np.sqrt(variance(a, b) + variance(b, a)))


def sorted_scores():
    """Single-region counts in the earlier expression samples with no fitting.

    The D projection includes all rows with complete promoter-side calls.
    The G projection requires a complete reporter. Report both denominators.
    """
    from itertools import product
    from expression.model import basis
    from expression import source

    prom = source.counts()
    reporter = regions.counts()
    bits, _ = basis(11)
    marked = 7 - bits[:, :7].sum(axis=1)
    out = []
    for mode, rep, on, off in product(MODES, source.REPS, source.DOSES, source.DOSES):
        m = "dedup" if mode == "unique" else "full"
        row = dict(mode=mode, rep=rep, on=on, off=off)
        d, g = [], []
        for dose, label in ((on, "ON"), (off, "OFF")):
            _, raw = prom[m, "promoter", dose, rep, label]
            a = np.bincount(marked, weights=raw, minlength=8)
            b = reporter[m, "reporter", dose, rep, label].sum(axis=(0, 2))
            require(0 < b.sum() <= a.sum(), "Sorted sample sizes")
            row["down_" + label.lower()] = int(a.sum())
            row["gap_" + label.lower()] = int(b.sum())
            d.append(a)
            g.append(b)
        for tag, (x, y) in (("down", d), ("gap", g)):
            row[tag + "_rank"] = rank(x, y)
            row[tag + "_difference"] = avg(x) - avg(y)
        out.append(row)
    return out


def freeze():
    """Train only on the Costa groups, once per counting convention."""
    inputs = regions.counts()
    lookup = features()
    shape = (15, 14, 27)
    matrix = regions.design(shape)["three"]
    models = {}
    for m in MODES:
        source = "dedup" if m == "unique" else "full"
        # Average within labels so larger libraries have no greater weight.
        train = np.array(
            [
                np.mean(
                    [
                        y.ravel() / y.sum()
                        for (mode, assay, d, r, g), y in inputs.items()
                        if (mode, assay, g) == (source, "reporter", label)
                    ],
                    axis=0,
                )
                for label in ("OFF", "ON")
            ]
        )
        require(np.allclose(train.sum(1), 1), "Training mass")
        logits = logistic(matrix, train)
        # Rank ties are fixed on the complete Costa domain before transfer.
        _, bins = np.unique(np.round(logits, 10), return_inverse=True)
        codes = np.ravel_multi_index(
            (lookup["edge"], lookup["gap"], lookup["outer"]), shape
        )
        models[m] = bins[codes], len(np.unique(bins))
    return models


def score(x, y, model):
    u, a = unpack(x)
    v, b = unpack(y)
    index, n = model
    out = {}
    for k in GROUPS:
        out[k + "_rank"] = rank(a[k], b[k])
        out[k + "_difference"] = avg(a[k]) - avg(b[k])

    def reduce_w(w):
        return np.bincount(index, weights=w, minlength=n)

    out["score_rank"] = rank(reduce_w(u), reduce_w(v))
    out["down_minus_gap"] = out["down_rank"] - out["gap_rank"]
    out["iid_scale"] = noise(*(w.reshape(SHAPE).sum(axis=(2, 3)) for w in (u, v)))
    return out


def bounds(x, y):
    """All assignments of unobserved targets on conversion-passing rows."""
    result = {}
    for region, n in (("down", 8), ("gap", 14)):

        def hist(r, how):
            v = array(r[f"{region}_{how}"], n)
            require(
                v.sum() == int(r["joint" if how == "joint" else "converted"]), "Support"
            )
            return v

        result[region + "_min"] = rank(hist(x, "lo"), hist(y, "hi"))
        result[region + "_max"] = rank(hist(x, "hi"), hist(y, "lo"))
        result[region + "_joint"] = rank(hist(x, "joint"), hist(y, "joint"))
    # Both extrema are attainable because D and G contain disjoint sites.
    result["diff_min"] = result["down_min"] - result["gap_max"]
    result["diff_max"] = result["down_max"] - result["gap_min"]
    result["diff_joint"] = result["down_joint"] - result["gap_joint"]
    return result
