"""Check frozen forecasts on saved double substitutions, without refitting."""

from math import log

import numpy as np

from . import conditional_forecast as cond
from .core import check
from .combination_search import counts, BATCH

PREDICTORS = ("product", "add", "stronger", "mean", "original")
ASSOCIATION = ("product", "original", "mean", "independent")


def predictions(train):
    """Smoothed probabilities for one pair of positions or an array of pairs."""
    raw = np.asarray(train, dtype=float)
    check(
        raw.ndim in (2, 3)
        and len(raw) == 3
        and raw.shape[-1] == 4
        and np.isfinite(raw).all()
        and (raw >= 0).all()
        and raw.size
        and raw.sum(axis=-1).min() > 0
        and np.ptp(raw.sum(axis=-1)) == 0,
        "Need WT and two single-edit tables of equal positive depth",
    )
    p, a, b = (raw + 0.5) / (raw.sum(axis=-1).max() + 2)
    add = np.maximum(a + b - p, 0)
    times = a * b / p
    da, db = abs(raw[1:] - raw[0]).sum(axis=-1, keepdims=True)
    return dict(
        product=times / times.sum(axis=-1, keepdims=True),
        add=add / add.sum(axis=-1, keepdims=True),
        stronger=np.where(da >= db, a, b),
        mean=(a + b) / 2,
        original=p,
    )


def score(train, target):
    models = predictions(train)
    n, x, y = cond.margins(target)
    check(n > 0, "Require a positive check depth")
    lo, coef = cond.base(n, x, y)
    val = target[3] - lo
    observed = np.asarray(target) / n
    loss = {k: float(np.square(v - observed).sum()) for k, v in models.items()}
    bits = {}
    for name in ASSOCIATION:
        odds = 0.0 if name == "independent" else cond.log_odds(models[name])
        bits[name] = cond.law(coef, odds)[val] / log(2)
    return dict(loss=loss, bits=bits, support=len(coef))


def pairs(x):
    """All retained pairs for the four versions."""
    # x is the four aligned versions of one evaluation batch.
    v, n, w = x.shape
    check(
        v == 4 and n > 0 and w >= 2, "Need WT, both single edits and their combination"
    )
    a, b = np.triu_indices(w, 1)
    y = x.astype(np.int64)
    yes = y.sum(axis=1)
    co = (y.transpose(0, 2, 1) @ y)[:, a, b]
    left, right = yes[:, a], yes[:, b]
    return np.stack([n - left - right + co, right - co, left - co, co], axis=-1)


def fixed_models(average, original):
    """Preserve the mean single margins. Vary only the pairing.

    The odds ratio rises strictly from zero to infinity between the
    Fréchet endpoints. Compare cross products directly near the edges.
    """
    x = average[..., 2] + average[..., 3]
    y = average[..., 1] + average[..., 3]
    lo = np.maximum(x + y - 1, 0)
    hi = np.minimum(x, y)
    match = original[..., 0] * original[..., 3]
    unlike = original[..., 1] * original[..., 2]
    for _ in range(55):
        z = (lo + hi) / 2
        lower = (1 - x - y + z) * z * unlike < (x - z) * (y - z) * match
        lo, hi = np.where(lower, z, lo), np.where(lower, hi, z)

    def joint(t):
        return np.stack([1 - x - y + t, y - t, x - t, t], axis=-1)

    reference = joint((lo + hi) / 2)
    return dict(
        independent=joint(x * y),
        original_odds=reference,
        halfway=(reference + average) / 2,
    )


def whole_loss(table, target):
    """Average the cell-sum squared loss equally over all position pairs."""
    models = predictions(table[:3])
    models.update(fixed_models(models["mean"], models["original"]))
    return {
        k: float(np.square(v - target).sum(axis=-1).mean()) for k, v in models.items()
    }


def breakdown(d, n):
    """Walsh coordinates of a zero-sum four-cell contrast."""
    left, right, disagree = (
        d @ np.asarray([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]])
    ).transpose(2, 0, 1)

    def cross(m):
        return int(m[0] @ m[1])

    sites = cross(left) + cross(right)
    extra = cross(disagree)
    check(sites + extra == int((d[0] * d[1]).sum()), "Cell decomposition failed")
    scale = n**2 * d.shape[1]
    return dict(sites=sites / scale, disagreement=extra / scale)


def evaluate(x, cols, cell):
    """Two later batches, one frozen pair of sites, one selected cell union."""
    check(
        x.ndim == 3 and x.shape[1] % 2 == 0 and np.isin(x, [0, 1]).all(),
        "Require two equal batches of binary calls",
    )
    halves = np.split(x, 2, axis=1)
    n = len(halves[0][0])
    tables = [counts(a, cols, "pair") for a in halves]
    multi = [pairs(a) for a in halves]
    full = np.stack([p + z - a - b for p, a, b, z in multi])
    all_loss = [whole_loss(multi[i], multi[1 - i][3] / n) for i in (0, 1)]
    d = [np.array(p) + z - np.array(a) - np.array(b) for p, a, b, z in tables]
    scores = [score(tables[i][:3], tables[1 - i][3]) for i in (0, 1)]
    delta = sum(int(a[list(cell)].sum()) for a in d) / (2 * n) if cell else None
    return dict(
        half=n,
        tables=tables,
        selected=int(d[0] @ d[1]) / n**2,
        global_mean=int((full[0] * full[1]).sum()) / (n**2 * len(full[0])),
        components=breakdown(full, n),
        all_loss={k: (all_loss[0][k] + all_loss[1][k]) / 2 for k in all_loss[0]},
        pair_count=len(full[0]),
        realized=delta,
        loss={k: (scores[0]["loss"][k] + scores[1]["loss"][k]) / 2 for k in PREDICTORS},
        bits={
            k: (scores[0]["bits"][k] + scores[1]["bits"][k]) / 2 for k in ASSOCIATION
        },
        support=[r["support"] for r in scores],
    )


def matches(w):
    """Use the published archive's validated IDs, otherwise actual allele signatures."""
    singles = {k for k, v in w.edits.items() if len(v) == 1}
    doubles = {k for k, v in w.edits.items() if len(v) == 2}
    mapping = {}
    if not doubles:
        return mapping
    if w.archive_original:
        for name in sorted(doubles):
            parts = tuple(sorted(name.split("+")))
            check(
                len(parts) == 2
                and set(parts) <= singles
                and sorted(w.edits[name]) == sorted(w.edits[t][0] for t in parts)
                and parts not in mapping,
                "Unexpected archived double-edit identifier",
            )
            mapping[parts] = name
        return mapping
    by_allele = {}
    for t in sorted(singles):
        if t in w.alleles:
            by_allele.setdefault(w.alleles[t][0], []).append(t)
    for name in sorted(doubles):
        if name not in w.alleles:
            continue
        left, right = w.alleles[name]
        for a in by_allele.get(left, []):
            for b in by_allele.get(right, []):
                key = tuple(sorted([a, b]))
                check(
                    key not in mapping,
                    "Repeated double genotype. Keep one version for each pair of edits",
                )
                mapping[key] = name
    return mapping


def attach(doc, blocks):
    """Evaluate only after freezing the discovery result. Never change a site choice."""
    by_name = {w.name: w for w in blocks}
    extra = {}
    if doc["source"] == "archive":
        from .within_scan import supplements

        extra = supplements(blocks)
    for window in doc["windows"]:
        w = by_name[window["window"]]
        lookup = matches(w)
        p = np.array(
            [r["site"] for r in window["positions"] if r["why"] == "retained"],
            dtype=int,
        )
        for c in window["combinations"]:
            a, b = c["first"], c["second"]
            tag = lookup.get((a, b))
            if tag is None:
                continue
            c["double"] = tag
            r = c["rules"][1]
            check(r["family"] == "pair", "Expected pair screen")
            if not r["sites"]:
                c["unavailable"] = "no retained pair"
                continue
            if not np.isin(p, w.positions[tag]).all():
                c["unavailable"] = "changed double grid"
                continue
            tags = ["WT", a, b, tag]
            if any(len(w.predictions[t]) < 3 * BATCH for t in tags):
                c["unavailable"] = "short double"
                continue
            indices = [np.searchsorted(w.positions[t], p) for t in tags]
            x = np.stack(
                [
                    w.predictions[t][BATCH : 3 * BATCH, ix]
                    for t, ix in zip(tags, indices, strict=True)
                ]
            )
            if not np.isin(x, [0, 1]).all():
                c["unavailable"] = "missing double calls"
                continue
            cols = np.searchsorted(p, r["sites"]).tolist()
            check(p[cols].tolist() == r["sites"], "Pair outside grid")
            out = evaluate(x, cols, r["event"])
            # Only the selected pair enters the forecast benchmark. Keep
            # descriptive double counts for the other frozen choices.
            for rule in c["rules"]:
                if not rule["sites"]:
                    continue
                where = np.searchsorted(p, rule["sites"]).tolist()
                rule["double_tables"] = counts(
                    x[3].reshape(2, BATCH, len(p)), where, rule["family"], rule["span"]
                )
            check(
                [list(map(list, v[:3])) for v in out["tables"]] == r["tables"][1:],
                "Batch mismatch",
            )
            c["check"] = out
            follow = extra.get(w.name, {})
            if all(t in follow for t in tags):
                n = min(len(follow[t]) for t in tags)
                check(
                    n > 0
                    and n % 32 == 0
                    and all(
                        np.array_equal(w.positions[t], w.positions["WT"]) for t in tags
                    ),
                    "Unaligned additional draws",
                )
                more = np.stack([follow[t][:n, indices[0]] for t in tags])
                c["extra"] = evaluate(more, cols, r["event"])
    return doc
