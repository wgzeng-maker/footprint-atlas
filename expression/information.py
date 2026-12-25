"""How much label information beyond all single positions and the count histogram?

This post hoc diagnostic uses the held library moments. None of the scores
that use those moments are forecasts. See METHODS.md for the bound and scope.
"""

import argparse
from itertools import product
from statistics import mean

import numpy as np
from scipy.special import xlogy

from activation.tables import table
from .source import counts, require, MODES, REPS, DOSES, NAMES, ROOT
from .model import allocation, basis, LOG2, logistic, loss, split


def relative_entropy(data, reference):
    """KL between two equally weighted joint tables. Conditional pool fixed."""
    keep = data > 0
    require(np.all(reference[keep] > 0), "Missing support")
    return float(xlogy(data[keep], data[keep] / reference[keep]).sum() / (2 * LOG2))


def diagnostic(test, surrogate, direction):
    """Apply an external shift of log odds to the held additive fit."""
    pool = test.sum(axis=0)
    require(np.allclose(pool, surrogate.sum(axis=0)), "Pool mismatch")
    use = pool > 0
    q = surrogate[:, use]
    p = test[:, use]
    v = direction[use]
    # One class can be forced in a protection-count stratum. A finite
    # logit increment leaves those labels untouched, including pure ties.
    pred = q.copy()
    pred[1] *= np.exp(v)
    pred *= pool[use] / pred.sum(axis=0)
    additive_loss = -float(xlogy(q, q / pool[use]).sum() / (2 * LOG2))
    empirical = relative_entropy(p, q)
    residual = relative_entropy(p, pred)
    lower = float(
        xlogy(p, np.divide(pred, q, out=np.ones_like(q), where=q > 0)).sum()
        / (2 * LOG2)
    )
    require(
        abs(lower - (empirical - residual)) < 1e-10 and residual >= -1e-10,
        "Likelihood identity",
    )
    return dict(
        additive_bits=additive_loss,
        table_divergence_bits=empirical,
        tilt_gain_bits=lower,
        residual_bits=residual,
    )


def analysis(data):
    rows = []
    for mode, region in product(MODES, NAMES):
        bits, designs = basis(11 if region == "promoter" else 14)
        tests = [(d, d) for d in DOSES]
        if region == "motif":
            tests.extend([(2, 4), (2, 5)])
        for r, (on, off) in product(REPS, tests):
            train, test = split(data, mode, region, r, on, off)
            base, pair = (logistic(designs[k], train) for k in ("baseline", "full"))
            null, gap = allocation(bits, test)
            diag = diagnostic(test, null, pair - base)
            unadapted = loss(pair, test)
            require(loss(base, test) >= diag["additive_bits"] - 1e-8, "Oracle baseline")
            rows.append(
                dict(
                    mode=mode,
                    region=region,
                    rep=r,
                    on=on,
                    off=off,
                    full_bits=unadapted,
                    oracle_minus_full_bits=diag["additive_bits"] - unadapted,
                    moment_error=gap,
                    **diag,
                )
            )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = analysis(counts())
    table("information", rows, args.write, directory=ROOT / "results")
    for reg in NAMES:
        x = [
            r
            for r in rows
            if r["mode"] == "dedup" and r["region"] == reg and r["off"] == r["on"]
        ]
        gain = mean(r["tilt_gain_bits"] for r in x)
        print(f"{reg:9}   conditional log loss improvement {gain:+.5f} bits per row")


if __name__ == "__main__":
    main()
