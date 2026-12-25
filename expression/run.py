"""Cross-replicate scoring, loss decomposition and decision for sorted libraries."""

import argparse
from itertools import product
from statistics import mean

import numpy as np

from activation.tables import table
from .source import DOSES, REPS, ROOT, counts, require
from .model import LOG2, PENALTY, allocation, auc, basis, logistic, loss, split

OUT = ROOT / "results"
LAMBDA = (PENALTY / 10, PENALTY, 10 * PENALTY)
MODELS = ("count", "baseline", "local", "full")


def compare(data, mode, region, on, off, rep, penalty):
    train, test = split(data, mode, region, rep, on, off)
    n = 11 if region == "promoter" else 14
    bits, matrices = basis(n)
    z = {k: logistic(x, train, penalty) for k, x in matrices.items()}
    null, gap = allocation(bits, test)
    losses = {k: loss(q, test) for k, q in z.items()}
    aucs = {k: auc(q, test) for k, q in z.items()}
    base = losses["baseline"]
    null_gain = loss(z["baseline"], null) - loss(z["full"], null)
    interaction = (test[1] - null[1]) @ (z["full"] - z["baseline"]) / (2 * LOG2)
    require(abs(loss(z["baseline"], null) - base) < 2e-8, "Lower moments changed")
    require(
        abs(base - losses["full"] - null_gain - interaction) < 1e-10,
        "Loss decomposition",
    )
    early = test @ bits.sum(axis=1)
    row = dict(
        mode=mode,
        region=region,
        on=on,
        off=off,
        rep=rep,
        penalty=penalty,
        n_on=int(data[mode, region, on, rep, "ON"][1].sum()),
        n_off=int(data[mode, region, off, rep, "OFF"][1].sum()),
        mean_protected_on=early[1],
        mean_protected_off=early[0],
    )
    for name in MODELS:
        row[f"{name}_bits"] = losses.get(name)
        row[f"{name}_auc"] = aucs.get(name)
    row.update(
        gain_bits=base - losses["full"],
        gain_auc=aucs["full"] - aucs["baseline"],
        surrogate_bits=null_gain,
        allocation_bits=interaction,
        moment_error=gap,
    )
    return row


def summarize(rows):
    result = {k: rows[0][k] for k in ("mode", "region", "penalty")}
    result["tests"] = len(rows)
    for k, v in rows[0].items():
        if k.endswith(("_auc", "_bits")):
            result[k] = mean(r[k] for r in rows) if v is not None else None

    def both(selected):
        return int(
            all(mean(r[k] for r in selected) > 0 for k in ("gain_bits", "gain_auc"))
        )

    result["wins"] = sum(both([r]) for r in rows)
    result["rep_wins"] = sum(both([r for r in rows if r["rep"] == v]) for v in REPS)
    result["dose_wins"] = sum(both([r for r in rows if r["on"] == v]) for v in DOSES)
    return result


def decision(summary):
    methods = {(r["mode"], r["region"], r["penalty"]): r for r in summary}
    x = methods["dedup", "motif", PENALTY]
    c = methods["dedup", "spike", PENALTY]
    alter = [
        methods["dedup", "motif", weight] for weight in LAMBDA if weight != PENALTY
    ]
    alter.append(methods["full", "motif", PENALTY])
    tests = dict(
        half_centibit=x["gain_bits"] >= 0.005,
        one_auc_point=x["gain_auc"] >= 0.01,
        both_reps=x["rep_wins"] == 2,
        three_doses=x["dose_wins"] >= 3,
        sensitivity=all(min(r["gain_bits"], r["gain_auc"]) > 0 for r in alter),
        above_spike=all(x[k] > max(c[k], 0) for k in ("gain_bits", "gain_auc")),
    )
    return {k: int(v) for k, v in tests.items()} | {"passes": int(all(tests.values()))}


def analysis(data):
    coverage = []
    for (mode, region, dose, rep, label), (n, x) in data.items():
        bits, _ = basis(11 if region == "promoter" else 14)
        coverage.append(
            dict(
                mode=mode,
                region=region,
                dose=dose,
                rep=rep,
                sort=label,
                rows=n,
                kept=int(x.sum()),
                unresolved=int(n - x.sum()),
                patterns=int(np.count_nonzero(x)),
                mean_protected=(x @ bits.sum(axis=1)) / x.sum(),
            )
        )
    held = []
    summaries = []
    for mode, region in product(("dedup", "full"), ("motif", "spike", "promoter")):
        penalties = LAMBDA if mode == "dedup" and region == "motif" else (PENALTY,)
        for penalty in penalties:
            block = [
                compare(data, mode, region, d, d, r, penalty)
                for d, r in product(DOSES, REPS)
            ]
            held.extend(block)
            summaries.append(summarize(block))
    contrast = [
        compare(data, "dedup", "motif", 2, off, r, PENALTY)
        for off, r in product((4, 5), REPS)
    ]
    return dict(
        coverage=coverage,
        held=held,
        summary=summaries,
        decision=[decision(summaries)],
        across_doses=contrast,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    results = analysis(counts())
    for stem, rows in results.items():
        table(stem, rows, write=args.write, directory=OUT)
    for s in results["summary"]:
        print(
            f"{s['mode']:>5} {s['region']:<9} {s['penalty']:6.4f}   "
            f"gain {s['gain_bits']:+.5f} bits   AUROC change {s['gain_auc']:+.5f}"
        )
    print(
        "Meets screening rule"
        if results["decision"][0]["passes"]
        else "Below screening rule"
    )


if __name__ == "__main__":
    main()
