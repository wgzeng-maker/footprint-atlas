"""Measure the cost of discarding same-molecule links between edge and flank marks."""

import argparse
from dataclasses import dataclass
from itertools import product
from statistics import mean

import numpy as np
from scipy.optimize import lsq_linear

from activation.extract import require
from activation.tables import table
from . import RESULTS
from .reporters import SAMPLES, TIMES, WIDTHS, METHODS, read_tf
from . import flank_source

LAYOUTS = ("nearest", "shared")
MODELS = ("constant", "inner", "outer", "product", "full")
PROBES = ("edges", "one_open", "two_open")
PENALTIES = (0.1, 0.01, 1.0)
# Probe order in the source table is genomic. For scoring, group into inside and outside.
CODES = np.array(list(product(range(3), repeat=4)))
BITS = np.array(list(product(range(2), repeat=4)))[:, [2, 0, 1, 3]]
COMPATIBLE = ((CODES[:, None, :] == 2) | (CODES[:, None, :] == BITS)).all(2)
KNOWN = (CODES != 2).all(1)
IDX = COMPATIBLE[KNOWN].argmax(1)
INNER, OUTER = np.divmod(np.arange(16), 4)
RULES = dict(
    edges=(INNER == 3),
    one_open=((INNER == 3) & (OUTER != 3)),
    two_open=((INNER == 3) & (OUTER == 0)),
)


def limits(scores):
    """Exact rate limits for all completions of a single four-probe block."""
    a = np.broadcast_to(scores, (81, 16))
    return np.where(COMPATIBLE, a, np.inf).min(1), np.where(COMPATIBLE, a, -np.inf).max(
        1
    )


def vectors(hist):
    cells = hist[KNOWN]
    joint = np.bincount(IDX, weights=cells, minlength=16).reshape(4, 4)
    require(joint.sum() > 0, "No complete probes")
    joint /= joint.sum()
    inner = joint.sum(1)
    outer = joint.sum(0)
    return dict(
        constant=np.ones(1),
        inner=inner,
        outer=outer,
        product=np.outer(inner, outer).ravel(),
        full=joint.ravel(),
    )


@dataclass
class Sample:
    tag: dict
    value: float
    hist: np.ndarray
    x: dict


def prepare():
    tf = read_tf()
    data = {}
    for r in flank_source.read():
        s, rp, b, n, t, j = (
            r["series"],
            int(r["rep"]),
            int(r["background"]),
            int(r["sites"]),
            int(r["minute"]),
            int(r["motif"]),
        )
        method, layout = r["method"], r["layout"]
        h = tf[n, t, b, s, rp]
        a = sum(v for i, v in h.items() if i & (1 << (n - j)))
        c = np.array(r["cells"].split("|"), int)
        tag = dict(
            sites=n,
            minute=t,
            background=b,
            motif=j,
            series=s,
            rep=rp,
            layout=layout,
            method=method,
            left=int(r["left"]),
            right=int(r["right"]),
            n_tf=sum(h.values()),
            hits=a,
            n_raw=int(c.sum()),
            n_complete=int(c[KNOWN].sum()),
        )
        data[n, t, b, j, s, rp, method, layout] = Sample(
            tag, a / sum(h.values()), c, vectors(c)
        )
    require(len(data) == 2080, "Layout mismatch")
    return data


def fit(samples, key, penalty):
    x = np.stack([s.x[key] for s in samples])
    y = np.array([s.value for s in samples])
    p = x.shape[1]
    # Unit responses, each observation weighted equally. Strict convexity at positive penalty.
    design = np.vstack([x, np.sqrt(penalty) * np.eye(p)])
    target = np.r_[y, np.full(p, np.sqrt(penalty) * y.mean())]
    solve = lsq_linear(design, target, bounds=(0, 1), method="bvls", tol=1e-13)
    require(
        solve.success
        and solve.optimality < 1e-8
        and min(solve.x) >= -1e-10
        and max(solve.x) <= 1 + 1e-10,
        "Nonoptimal bounded score",
    )
    return np.clip(solve.x, 0, 1)


def point(sample, model):
    pred = {key: float(b @ sample.x[key]) for key, b in model.items()}
    pred["broken"] = float(model["full"] @ sample.x["product"])
    pred.update({k: float(sample.x["full"] @ f) for k, f in RULES.items()})
    return pred


def detailed(sample, model, reference):
    pred = point(sample, model)
    row = dict(**sample.tag, tf=sample.value, copy=reference.value, **pred)
    for name, scores in dict(
        inner=model["inner"][INNER],
        outer=model["outer"][OUTER],
        full=model["full"],
        **RULES,
    ).items():
        lo, hi = (float(v @ sample.hist / sample.hist.sum()) for v in limits(scores))
        require(0 <= lo <= hi <= 1 + 1e-12, "Unexpected interval")
        row[name + "_low"] = lo
        row[name + "_high"] = hi
    return row


def evaluation(a, b=None):
    keys = ("constant", "inner", "outer", "product", "full", "broken", *PROBES, "copy")

    def delta(k):
        return a[k] if b is None else a[k] - b[k]

    return {name: abs(delta(name) - delta("tf")) for name in keys}


def summarize(columns):
    """Equalize design/time combinations after computing within-design mean errors."""
    return {
        name: mean(mean(d[name] for d in g) for g in columns) for name in columns[0][0]
    }


def run():
    data = prepare()
    fits = []
    details = []
    summary = []
    design = []
    for method, layout, penalty in product(METHODS, LAYOUTS, PENALTIES):
        prefix = dict(method=method, layout=layout, penalty=penalty)
        values = {}
        for n in WIDTHS:
            learn = [
                v
                for (w, t, b, j, s, r, m, view), v in data.items()
                if w != n
                and b
                and (s, r) == SAMPLES[0]
                and (m, view) == (method, layout)
            ]
            require(len(learn) == 4 * (sum(WIDTHS) - n), "Training split changed")
            coeffs = {name: fit(learn, name, penalty) for name in MODELS}
            for name, coeff in coeffs.items():
                fits.append(
                    dict(
                        **prefix,
                        omitted=n,
                        model=name,
                        train=len(learn),
                        weights="|".join(f"{x:.11f}" for x in coeff),
                    )
                )
            for (s, r), t, b, j in product(
                SAMPLES[1:], TIMES, range(3), range(1, n + 1)
            ):
                if b == 0 and layout == "shared":
                    continue
                sample = data[n, t, b, j, s, r, method, layout]
                copy = data[n, t, b, j, *SAMPLES[0], method, layout]
                if penalty == PENALTIES[0]:
                    row = detailed(sample, coeffs, copy)
                    details.append(row)
                else:
                    row = dict(
                        tf=sample.value, copy=copy.value, **point(sample, coeffs)
                    )
                values[s, r, t, n, b, j] = row
        for s, r in SAMPLES[1:]:
            for metric in ("difference", "first", "levels", "spaced"):
                if metric == "spaced" and layout == "shared":
                    continue
                blocks = []
                key = dict(**prefix, series=s, rep=r, metric=metric)
                for n, t in product(WIDTHS, TIMES):
                    col = []
                    for j in range(1, n + 1):
                        a, b = [values[s, r, t, n, z, j] for z in (1, 2)]
                        if metric == "spaced":
                            col.append(evaluation(values[s, r, t, n, 0, j]))
                        if metric == "levels":
                            col.extend([evaluation(a), evaluation(b)])
                        if metric == "difference" or (metric == "first" and j == 1):
                            col.append(evaluation(a, b))
                    blocks.append(col)
                    if penalty == PENALTIES[0]:
                        design.append(
                            dict(
                                **key,
                                sites=n,
                                minute=t,
                                cases=len(col),
                                **summarize([col]),
                            )
                        )
                score = summarize(blocks)
                summary.append(
                    dict(
                        **key,
                        **score,
                        improvement=score["product"] - score["full"],
                        useful=int(score["product"] - score["full"] >= 0.01),
                    )
                )
    require(
        len(details) == 1560
        and len(fits) == 240
        and len(summary) == 126
        and len(design) == 336,
        "Missing estimates",
    )
    return dict(
        flank_rates=details,
        flank_models=fits,
        flank_scores=summary,
        flank_designs=design,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    out = run()
    for name, rows in out.items():
        table(name, rows, opts.write, RESULTS)
    print("Mean absolute error (points), equal designs")
    keys = (
        "constant",
        "inner",
        "outer",
        "product",
        "full",
        "broken",
        *PROBES,
        "copy",
        "improvement",
    )
    print(*keys)
    for row in out["flank_scores"]:
        if row["penalty"] == 0.1 and row["metric"] == "difference":
            print(
                row["method"],
                row["layout"],
                row["series"],
                row["rep"],
                *(round(100 * row[k], 2) for k in keys),
            )


if __name__ == "__main__":
    main()
