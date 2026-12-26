"""Hold two constructs out and check the ladder's design confounders."""

import argparse
from collections import defaultdict
from itertools import product
from statistics import fmean

from footprint_atlas.coupling import CODES
from patches.tables import data, emit, require
from reuse.audit import CELLS
from swaps.audit import local, VIEWS
from .study import (
    OUT,
    Ledger,
    avg,
    dec,
    estimate,
    forecast,
    odds,
    point,
    reconstruct,
    score,
    scores,
)


def counts():
    # The full archive interleaves missing states. Convert by names, once at import.
    order = tuple(
        CELLS.index("n" + s.replace("0", "M").replace("1", "U")) for s in CODES
    )
    d = {key: tuple(h[i] for i in order) for key, h in local().items()}
    for (bg, k, s), values in reconstruct().items():
        require(
            tuple(tables(d, s[:-1], "480", s[-1], "gapped", bg[-1], k)) == values,
            "Library projection disagrees with primary data",
        )
    return d


def tables(d, series, t, rep, view, b, k):
    return [d[series, t, str(rep), view, str(b), str(j), str(k)] for j in range(10)]


def stress(d, ledger):
    for case in ("gapped", "relaxed", "complete", "unique", "early", "late"):
        rows = []
        for name, rep, b, k in product(
            ("main", "control"), (1, 2), (1, 2), range(1, 10)
        ):
            minute = {"early": "120", "late": "2880" if name == "main" else "1440"}.get(
                case, "480"
            )
            view = case if case in VIEWS else "gapped"
            target = tables(d, name, minute, rep, view, b, k)
            source = tables(d, name, minute, 3 - rep, view, b, k)
            row = point(target[k])
            train = {i: h for i, h in enumerate(source) if i != k}
            label = name + str(rep)
            _, intervals, pred, _ = forecast(
                f"{case}-{label}-{b}-{k}", train, k, k, row.rates, ledger
            )
            pred["same_dna"] = estimate(
                float(row.left), float(row.right), odds(source[k])
            )
            rows.append(
                score(
                    dict(
                        sample=label,
                        where="changed",
                        observed=dec(row.low),
                        **{m: dec(x) for m, x in pred.items()},
                    ),
                    intervals,
                    row.low,
                )
            )
        # Only the changed blocks were requested in this check.
        for r in scores(rows):
            yield dict(case=case, **r)


def fit(training, k):
    """Forecast both hidden log odds without access to either version."""
    require(set(training) == set(range(10)) - {k - 1, k}, "Wrong training versions")
    m = fmean(training.values())
    center = fmean(training)
    slope = sum((j - center) * v for j, v in training.items()) / sum(
        (j - center) ** 2 for j in training
    )
    predictions = dict(
        common=(m, m),
        line=tuple(m + slope * (j - center) for j in (k - 1, k)),
        nearest=(training[k - 2], training[k + 1]),
    )
    for cut in range(1, 10):
        means = [
            fmean(v for j, v in training.items() if (j >= cut) == side)
            for side in (False, True)
        ]
        predictions[f"cut{cut}"] = tuple(means[int(j >= cut)] for j in (k - 1, k))
    predictions["motif"] = predictions[f"cut{k}"]
    return predictions


def differences(x, y, training, k):
    models = fit(training, k)
    models["independent"] = (0.0, 0.0)
    out = {}
    for m, (a, b) in models.items():
        q, r = estimate(*map(float, x.rates), a), estimate(*map(float, y.rates), b)
        out[m] = (q, r)
    return out


def both_hidden(d):
    for (name, t), view, rep, b, k in product(
        sorted({key[:2] for key in d}), VIEWS, (1, 2), (1, 2), range(2, 9)
    ):
        source = tables(d, name, t, 3 - rep, view, b, k)
        target = tables(d, name, t, rep, view, b, k)[k - 1 : k + 1]
        template = dict(
            series=name, setting=t, view=view, rep=rep, background=b, block=k
        )
        # Keep all models and the independent reference on the same comparisons.
        usable = all(sum(h[:4]) for h in source + target)
        if usable:
            x, y = map(point, target)
            training = {i: odds(h) for i, h in enumerate(source) if i not in (k - 1, k)}
            preds = differences(x, y, training, k)
            preds["same_dna"] = tuple(
                estimate(*map(float, w.rates), odds(h))
                for w, h in zip((x, y), source[k - 1 : k + 1])
            )
        for outcome in ("joint", "within"):
            valid = usable and (outcome == "joint" or (x.left > 0 and y.left > 0))
            record = dict(
                **template,
                outcome=outcome,
                support="ok" if valid else ("empty_left" if usable else "empty_table"),
            )
            if valid:
                a, b0 = (1, 1) if outcome == "joint" else (x.left, y.left)
                record.update(
                    observed=dec(y.low / b0 - x.low / a),
                    **{name: dec(r / b0 - q / a) for name, (q, r) in preds.items()},
                )
            else:
                record.update(
                    {
                        k: ""
                        for k in (
                            "observed",
                            "common",
                            "line",
                            "nearest",
                            *(f"cut{i}" for i in range(1, 10)),
                            "motif",
                            "independent",
                            "same_dna",
                        )
                    }
                )
            yield record


KEYS = ("series", "setting", "view", "rep", "outcome")
METHODS = ("independent", "common", "line", "nearest", "motif", "same_dna")


def summarize(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in KEYS)].append(r)
    for key, all_rows in groups.items():
        rows = [r for r in all_rows if r["support"] == "ok"]
        require(len(all_rows) == 14 and rows, "Unexpected design size")
        yield dict(
            zip(KEYS, key),
            used=len(rows),
            **{
                m: avg(abs(float(r[m]) - float(r["observed"])) for r in rows)
                for m in METHODS + tuple(f"cut{k}" for k in range(1, 10))
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    ledger = Ledger(
        OUT, args.refit or args.write, args.write, filename="stress_proofs.csv.gz"
    )
    d = counts()
    changes = list(both_hidden(d))
    emit("changes.csv.gz", changes, args.write, OUT)
    emit("change_scores.csv.gz", summarize(changes), args.write, OUT)
    secondary = list(stress(d, ledger))
    primary = [r for r in data(OUT / "scores.csv") if r["where"] == "changed"]
    require(
        [dict(case="gapped", **r) for r in primary]
        == [
            {k: str(x) for k, x in r.items()}
            for r in secondary
            if r["case"] == "gapped"
        ],
        "Reference projection does not reproduce primary scores",
    )
    emit("stress.csv", secondary, args.write, OUT)
    ledger.finish()


if __name__ == "__main__":
    main()
