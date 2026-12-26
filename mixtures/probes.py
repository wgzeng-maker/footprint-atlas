"""Conditional prediction from nonoverlapping chemical marks on the same read."""

import argparse
from functools import lru_cache
from itertools import product
from statistics import fmean

import numpy as np
from scipy.sparse import csr_matrix
from activation.extract import require
from activation.tables import table
from expression.model import auc
from expression.source import MODES, DOSES, REPS, LABELS, REGIONS
from . import probe_source as src, spatial
from .select import RESULTS

CONDITIONS = ("absent", "local", "shifted")
PRIMARY = ("both", "either")


def load():
    samples = {}
    for r in src.stored():
        key = (
            r["mode"],
            r["assay"],
            int(r["dose"]),
            int(r["rep"]),
            r["sort"],
            r["target"],
            r["context"],
        )
        code = np.array(r["codes"].split("|"), np.int64)
        counts = np.array(r["counts"].split("|"), np.int64)
        require(
            len(code) == len(counts)
            and code.min() >= 0
            and code.max() < 1 << 14
            and np.all(np.diff(code) > 0)
            and counts.min() > 0
            and key not in samples
            and counts.sum() == int(r["complete"]) <= int(r["rows"]),
            "Invalid probe histogram",
        )
        hist = np.zeros(1 << 14)
        hist[code] = counts
        samples[key] = (int(r["rows"]), hist)
    expected = set(
        product(MODES, REGIONS, DOSES, REPS, LABELS, src.TARGET, src.CONTEXT)
    )
    require(set(samples) == expected, "Incomplete views")
    for key, (rows, h) in samples.items():
        v = h.reshape(128, 128)

        def other(view):
            n, a = samples[key[:5] + view]
            require(n == rows, "Library size changed")
            return a.reshape(128, 128)

        require(
            np.array_equal(v.sum(0), other((key[5], "either")).sum(0))
            and np.array_equal(v.sum(1), other(("both", key[6])).sum(1)),
            "Inconsistent projection",
        )
    return samples


@lru_cache(maxsize=2)
def design(shift):
    _, terms, adjacent = spatial.structure(7)
    z = terms["sites"]
    x = np.tile(z, (128, 1))
    context = np.repeat(np.roll(z, shift, axis=1), 128, axis=0)
    group = np.repeat(np.arange(128), 128) * 8 + x.sum(1).astype(int)
    pos = np.column_stack([x, x * context])
    member = csr_matrix((np.ones(len(group)), (np.arange(len(group)), group)))
    return (pos, np.column_stack([pos, np.tile(adjacent, 128)])), group, member


def estimate(h, condition):
    """Log probabilities for every (context, pattern), normalized within (context, K)."""
    if condition == "absent":
        reduced = h.reshape(128, 128).sum(0)
        fits = [spatial.fit(reduced, v) for v in ("sites", "neighbors")]
        return np.array([np.tile(f[0], 128) for f in fits]), max(f[-1] for f in fits)
    require(condition in CONDITIONS, "Unknown context")
    features, g, m = design(0 if condition == "local" else 3)
    fits = [spatial.fit_grouped(h, x, g, m, 1.0) for x in features]
    return np.array([f[0] for f in fits]), max(f[-1] for f in fits)


def compare(samples, mode, assay, dose, test, target, context):
    def get(rep):
        return [
            samples[mode, assay, dose, rep, label, target, context] for label in LABELS
        ]

    train = 3 - test
    training = get(train)
    held = get(test)
    freq = np.array([h / h.sum() for _, h in held])
    common = dict(
        mode=mode,
        assay=assay,
        dose=dose,
        test=test,
        train=train,
        target=target,
        context=context,
    )
    ranks = []
    scores = []
    for condition in CONDITIONS:
        fitted = [estimate(v, condition) for n, v in training]
        for (pred, err), p, (n, h), sort in zip(
            fitted, freq, held, LABELS, strict=True
        ):
            a, b = -pred @ p
            scores.append(
                dict(
                    **common,
                    sort=sort,
                    condition=condition,
                    rows=n,
                    complete=int(h.sum()),
                    max_gradient=err,
                    sites=float(a),
                    neighbors=float(b),
                    gain=float(a - b),
                )
            )
        log_ratio = fitted[1][0] - fitted[0][0]
        a, b = [auc(row, freq) for row in log_ratio]
        ranks.append(
            dict(**common, condition=condition, sites=a, neighbors=b, gain=b - a)
        )
    return scores, ranks


def prevalence(samples):
    _, _, adjacent = spatial.structure(7)
    rows = []
    for key, (size, h) in sorted(samples.items()):
        mode, assay, dose, test, label, target, context = key
        if context != "either":
            continue
        n = int(h.sum())
        k = int(h.reshape(128, 128).sum(0) @ (adjacent > 0))
        rows.append(
            dict(
                mode=mode,
                assay=assay,
                dose=dose,
                rep=test,
                sort=label,
                target=target,
                total=size,
                complete=n,
                unsupported=size - n,
                pairs_present=k,
                observed=k / n,
                lo=k / size,
                hi=(k + size - n) / size,
            )
        )
    return rows


def summaries(scores, ranks):
    means = []
    for mode, assay, test, view, condition in product(
        MODES, REGIONS, REPS, src.VIEWS, CONDITIONS
    ):
        target, context = view
        key = dict(
            mode=mode,
            assay=assay,
            test=test,
            target=target,
            context=context,
            condition=condition,
        )

        def match(rows):
            return [r for r in rows if all(r[k] == v for k, v in key.items())]

        a, b = match(scores), match(ranks)
        require(len(a) == 8 and len(b) == 4, "Sort/dose summary")
        means.append(
            dict(
                **key,
                **{
                    metric + "_" + name: fmean(v[name] for v in rows)
                    for metric, rows in (("loss", a), ("auc", b))
                    for name in ("sites", "neighbors", "gain")
                },
            )
        )
    return means


def decisions(summary):
    gate = []
    for target, context in src.VIEWS:
        d = [r for r in summary if r["target"] == target and r["context"] == context]
        for mode, rep in product(MODES, REPS):
            x = {
                (v["assay"], v["condition"]): v
                for v in d
                if v["mode"] == mode and v["test"] == rep
            }
            a, b, c = [x["reporter", k] for k in CONDITIONS]
            drop = 1 - b["loss_gain"] / a["loss_gain"] if a["loss_gain"] > 0 else None
            gap = c["loss_neighbors"] - b["loss_neighbors"]
            gate.append(
                dict(
                    target=target,
                    context=context,
                    mode=mode,
                    test=rep,
                    gain=a["loss_gain"],
                    with_context=b["loss_gain"],
                    with_shift=c["loss_gain"],
                    reduction=drop,
                    local_advantage=gap,
                    substantial=int(a["loss_gain"] > 0.01),
                    context_pass=int(
                        drop is not None
                        and drop >= 0.5
                        and gap >= 0.01
                        and c["loss_gain"] > b["loss_gain"]
                    ),
                    residual=int(b["loss_gain"] >= 0.01),
                    rank_gain=a["auc_gain"],
                    control_gain=x["spike", "absent"]["auc_gain"],
                    rank_pass=int(
                        a["auc_gain"] >= 0.02
                        and a["auc_gain"] > x["spike", "absent"]["auc_gain"]
                    ),
                    local_rank_gain=b["auc_gain"],
                    local_control_gain=x["spike", "local"]["auc_gain"],
                    local_rank_pass=int(
                        b["auc_gain"] >= 0.02
                        and b["auc_gain"] > x["spike", "local"]["auc_gain"]
                    ),
                )
            )
    return gate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    samples = load()
    scores, ranks = [], []
    for mode, assay, dose, rep, v in product(MODES, REGIONS, DOSES, REPS, src.VIEWS):
        a, b = compare(samples, mode, assay, dose, rep, *v)
        scores.extend(a)
        ranks.extend(b)
    means = summaries(scores, ranks)
    outcomes = decisions(means)
    for k, data in (
        ("prevalence", prevalence(samples)),
        ("probes", scores),
        ("probe_ranks", ranks),
        ("probe_means", means),
        ("probe_decision", outcomes),
    ):
        table(k, data, args.write, directory=RESULTS)
    for r in outcomes:
        if (r["target"], r["context"]) == PRIMARY:
            print(
                f"{r['mode']:6} test {r['test']}   neighbor gains   {r['gain']:+.4f} alone   {r['with_context']:+.4f} local   {r['with_shift']:+.4f} shifted   ranking gain {r['rank_gain']:+.2%}"
            )


if __name__ == "__main__":
    main()
