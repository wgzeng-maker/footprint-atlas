"""Check chromosome-separated ridge calibration using block QR and an augmented system."""

import numpy as np
from . import control
from .study import OUT
from triage.flags import data, require


def qr(inputs, fields):
    # Compress rows by QR after applying equal window and equal pair weights.
    # The objective for any coefficient vector is unchanged. Compute centering
    # and scaling from the orthogonal factor, independently of training moments.
    rows = np.empty((0, inputs[0].x.shape[1] + 2))
    for s in inputs:
        block = np.column_stack([np.ones(len(s.x)), s.x, s.y]) / np.sqrt(
            len(inputs) * len(s.y)
        )
        rows = np.linalg.qr(np.vstack([rows, block]), mode="r")
    intercept = rows[:, 0]
    require(abs(intercept @ intercept - 1) < 1e-12, "Weights")
    y = rows[:, -1]
    x = rows[:, 1:-1]
    means = intercept @ x
    centered = x - np.outer(intercept, means)
    scale = np.linalg.norm(centered, axis=0)
    result = []
    for tag in control.METHODS[2:]:
        cols = fields[tag]
        ids = cols[scale[cols] > 1e-6]
        z = np.column_stack([intercept, centered[:, ids] / scale[ids]])
        penalty = np.sqrt(0.001) * np.eye(z.shape[1])[1:]
        fit = np.linalg.lstsq(
            np.vstack([z, penalty]), np.r_[y, np.zeros(len(ids))], rcond=None
        )[0]
        beta = np.zeros(z.shape[1] + len(means) - len(ids))
        beta[ids + 1] = fit[1:] / scale[ids]
        beta[0] = fit[0] - means @ beta[1:]
        result.append(beta)
    return np.column_stack(result)


def run():
    raw = data(OUT.parents[1] / "support/provenance/recount.csv")
    chrom = {z["window"]: z["region"].split(":")[0] for z in raw}
    windows = list(control.data.files("archive"))
    coefs = control.fit(windows, chrom)
    pred = {w.name: control.sample(w) for w in windows}
    require(
        sum(len(s.names) for s in pred.values()) == 415059,
        "Unexpected number of training-eligible outcomes",
    )
    for held in ("chr8", "chr16"):
        train = [pred[k] for k in sorted(pred) if k[0] == "W" and chrom[k] != held]
        model = qr(train, train[0].layout)
        maximum = 0
        for w in windows:
            if chrom[w.name] != held:
                continue
            s = pred[w.name]
            alt = s.x @ model[1:] + model[0]
            out = s.x @ coefs[held][1:] + coefs[held][0]
            maximum = max(maximum, float(np.max(np.abs(alt - out))))
            require(np.allclose(alt, out, rtol=0, atol=1e-8), "Disagreement with QR")
            # Directly recount the first, middle and last pairs from individual rows.
            for t in [0, len(s.names) // 2, -1]:
                i, j = np.searchsorted(w.positions["WT"], s.names[t])
                x = w.measured["WT"][:, [i, j]]
                x = x[(x >= 0).all(1)]
                q = w.predictions["WT"][:64, [i, j]]
                require(
                    len(x) >= 20 and (x[:, 0] == x[:, 1]).mean() == s.y[t],
                    "Outcome mismatch",
                )
                require((q[:, 0] == q[:, 1]).mean() == s.raw[t, 1], "Feature mismatch")
        print("Held", held, "maximum QR discrepancy", f"{maximum:.2g}")


if __name__ == "__main__":
    run()
