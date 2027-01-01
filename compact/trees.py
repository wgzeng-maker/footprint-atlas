"""Run the fixed nonlinear challenge with the same input roles and output target."""

import argparse
import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from threadpoolctl import threadpool_limits
from .control import sample, evaluate, METHODS, run, require
from pairing.study import CHROMS


def by_window(windows, chrom, short):
    z = {w.name: sample(w, nonlinear=True) for w in windows}
    for target in CHROMS:
        train = [k for k in z if k.startswith("W") and chrom[k] != target]
        test = [k for k in z if chrom[k] == target]
        require(
            set(train).isdisjoint(test)
            and len(train) == (40 if target == "chr8" else 60),
            "Bad training split",
        )
        x = np.vstack([z[k].x for k in train])
        y = np.concatenate([z[k].y for k in train])
        wt = np.concatenate(
            [np.full(len(z[k].y), len(y) / (len(z[k].y) * len(train))) for k in train]
        )
        require(np.isclose(wt.sum(), len(y)), "Training weights")
        forecasts = {k: [z[k].raw] for k in test}
        for mode in METHODS[2:]:
            print(
                "Held",
                target,
                mode,
                len(train),
                "training regions",
                len(test),
                "test regions",
                flush=True,
            )
            cols = z[train[0]].layout[mode]
            # Match the hyperparameters in pairing.trees.score without using
            # that study's two-read outcome, pair weights or selection rule.
            m = HistGradientBoostingRegressor(
                max_iter=80,
                learning_rate=0.08,
                max_leaf_nodes=15,
                min_samples_leaf=100,
                early_stopping=False,
                random_state=319,
                loss="squared_error",
            )
            m.fit(x[:, cols], y, sample_weight=wt)
            for k in test:
                require(np.array_equal(z[k].layout[mode], cols), "Changing roles")
                v = m.predict(z[k].x[:, cols])
                forecasts[k].append(np.round(np.clip(v, 0, 1), 6))
        for k in test:
            yield from evaluate(
                k, target, z[k], short[k], np.column_stack(forecasts[k])
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    with threadpool_limits(limits=1):
        run(p.parse_args().write, by_window, "tree")
