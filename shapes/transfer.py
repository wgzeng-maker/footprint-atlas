"""Do version-specific forecasts recover overlap counts given both site totals?"""

import argparse
from collections import defaultdict
from itertools import combinations
from math import fsum

import numpy as np
from activation.tables import table
from footprint_atlas import data, shapes, within, conditional_forecast as cf
from footprint_atlas.core import check
from hidden.saved import load, tails
from pairing.strains import forecasts, observe
from visibility.records_io import LIBS, VERSIONS
from .groups import case, FOCUS
from .location import additional
from .run import OUT

METHODS = ("other", "shared", "independent")
ROLES = ("original", "edited")
SEED = 35063


def average(values):
    present = [z for z in values if z is not None]
    return fsum(present) / len(present) if present else None


def collapse(rows):
    check(bool(rows), "Nothing to score")
    result = dict(
        tables=len(rows),
        variable=sum(r["variable"] for r in rows),
        defined=sum(r["defined"] for r in rows),
    )
    result.update(
        {
            k: average(z[k] for z in rows)
            for k in rows[0]
            if k not in result and k != "n"
        }
    )
    return result


def forecast(train, test):
    theta = [cf.log_odds(t, 0.5) for t in train]
    return [cf.evaluate(c, theta[i], theta[1 - i]) for i, c in enumerate(test)]


def predictions(x, y):
    """All four-of-eight splits, paired draws in like-numbered blocks."""
    out = [[], []]
    counts = np.array(
        [
            [within.counts(group) for group in batch.reshape(8, 16, 2)]
            for batch in (x[:128], y[:128])
        ]
    )
    totals = counts.sum(1)
    for half in combinations(range(8), 4):
        train = counts[:, half].sum(1)
        for acc, z in zip(
            out, forecast(train.tolist(), (totals - train).tolist()), strict=True
        ):
            acc.append(z)
    yield "primary", 64, out
    if len(x) >= 128 + 320:
        for length in (64, 256):
            train = [within.counts(z[128 : 128 + length]) for z in (x, y)]
            test = [within.counts(z[128 + 256 : 128 + 320]) for z in (x, y)]
            yield "extra", length, [[r] for r in forecast(train, test)]
    if len(x) == 3520:
        for length in (128, 448, 960):
            out = [[], []]
            train = [within.counts(z[:length]) for z in (x, y)]
            for j in range(960, 3520, 64):
                test = [within.counts(z[j : j + 64]) for z in (x, y)]
                for acc, z in zip(out, forecast(train, test), strict=True):
                    acc.append(z)
            yield "focus", length, out


def simulations():
    more = tails(load())
    rows = []
    for w in data.checked(data.files("archive"), "predicted"):
        grid = shapes.prepare(w)
        versions = additional(w, grid, more)
        chosen = {}
        for key, stage, _, x, y, pick in case(grid, versions):
            chosen[key] = x, y, pick
        for key, (x, y, pick) in chosen.items():
            for stage, length, run in predictions(x, y):
                if stage == "focus":
                    check(key == FOCUS, "Unexpected extra depth")
                for role, group in zip(ROLES, run, strict=True):
                    rows.append(
                        dict(
                            stage=stage,
                            training=length,
                            window=w.name,
                            edit=key,
                            x=int(grid.sites[pick.group]),
                            y=int(grid.sites[pick.target]),
                            target=role,
                            **collapse(group),
                        )
                    )
    check(len(rows) == 2 * (719 + 2 * 100 + 3), "Simulated cases")
    return rows


def marginal(profile, i, j):
    """Sum a four-position pattern histogram or mass vector to the selected pair."""
    check(len(profile) == 16 and 0 <= i < j < 4, "Expected four binary positions")
    out = [0] * 4
    for h, q in enumerate(profile):
        k = 2 * ((h >> (3 - i)) & 1) + ((h >> (3 - j)) & 1)
        out[k] += q
    return tuple(out)


def experimental():
    rows = []
    for d, cols, pred in forecasts():
        masses = [[float(t) for t in profile] for profile in pred]
        for lib in (0, 1):
            for strict in (False, True):
                counts = observe(d, cols, lib, strict)[:2]
                for i, j in combinations(range(4), 2):
                    theta = [cf.log_odds(marginal(m, i, j)) for m in masses]
                    for k, tag in enumerate(VERSIONS):
                        cell = marginal(counts[k], i, j)
                        score = cf.evaluate(cell, theta[k], theta[1 - k])
                        rows.append(
                            dict(
                                locus=d.k,
                                library=LIBS[lib],
                                strict=int(strict),
                                first=i,
                                second=j,
                                target=tag,
                                matching=theta[k],
                                opposite=theta[1 - k],
                                **dict(
                                    zip(("oo", "oP", "Po", "PP"), cell, strict=True)
                                ),
                                **collapse([score]),
                            )
                        )
    check(len(rows) == 66 * 2 * 2 * 6 * 2, "Incomplete measured panel")
    return rows


def block_summary(groups, bootstrap=None):
    """Equal weight within locus. A missing target rate never scores an error."""
    out = []
    for control in METHODS:
        stats = []
        for _, g in sorted(groups.items()):
            a = average(row["error_matching"] for row in g)
            b = average(row["error_" + control] for row in g)
            stats.append(
                dict(
                    gain=average(row["gain_" + control] for row in g),
                    oracle=average(row["kl_" + control] for row in g),
                    optimal=average(row["optimal"] for row in g)
                    if control == "other"
                    else None,
                    matching_error=a,
                    control_error=b,
                    error_gain=b - a if a is not None else None,
                )
            )

        def pooled(k):
            return average(z[k] for z in stats)

        z = np.array([r["gain"] for r in stats])
        leave = (z.sum() - z) / (len(z) - 1) if len(z) > 1 else None
        if bootstrap is not None:
            check(z.shape == (66,), "Bootstrap size")
            lo, hi = np.quantile(z[bootstrap].mean(1), [0.025, 0.975])
        else:
            lo, hi = None, None
        sample = [row for g in groups.values() for row in g]
        out.append(
            dict(
                control=control,
                regions=len(groups),
                targets=len(sample),
                tables=sum(r["tables"] for r in sample),
                variable=sum(r["variable"] for r in sample),
                defined=sum(r["defined"] for r in sample),
                wins=int((z > 0).sum()),
                gain=pooled("gain"),
                omit_min=float(leave.min()) if leave is not None else None,
                omit_max=float(leave.max()) if leave is not None else None,
                low=float(lo) if lo is not None else None,
                high=float(hi) if hi is not None else None,
                implied_kl=pooled("oracle"),
                optimal=pooled("optimal"),
                matching_mae=pooled("matching_error"),
                control_mae=pooled("control_error"),
                mae_reduction=pooled("error_gain"),
            )
        )
    return out


def group_by(rows, labels, *, bootstrap=None):
    out = []
    for key, group in sorted(rows.items()):
        meta = dict(zip(labels, key, strict=True))
        out.extend({**meta, **z} for z in block_summary(group, bootstrap))
    return out


def collect():
    sims = simulations()
    measured = experimental()
    a, b = (
        defaultdict(lambda: defaultdict(list)),
        defaultdict(lambda: defaultdict(list)),
    )
    for r in sims:
        name = r["window"]
        sets = [name[0]]
        if name.startswith("R") and name != "R01" and r["stage"] != "focus":
            sets.append("no_R01")
        for panel in sets:
            for role in ("both", r["target"]):
                a[r["stage"], r["training"], panel, role][name].append(r)
    for r in measured:
        for role in ("both", r["target"]):
            b[r["strict"], r["library"], role][r["locus"]].append(r)
    # Identical region resamples in CII, CI and the two targets.
    ix = np.random.default_rng(SEED).integers(0, 66, size=(10000, 66))
    return dict(
        transfer_edits=sims,
        transfer_measured=measured,
        transfer_model=group_by(a, ("stage", "training", "panel", "target")),
        transfer_mouse=group_by(b, ("strict", "library", "target"), bootstrap=ix),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = collect()
    for k, v in out.items():
        table(k, v, args.write, OUT)
    for row in out["transfer_model"]:
        if row["target"] == "edited" and row["control"] == "other":
            print(
                row["panel"],
                row["stage"],
                row["training"],
                f"{row['gain']:+.4f} bits over original",
            )
    for row in out["transfer_mouse"]:
        if row["target"] == "both" and not row["strict"]:
            print(
                row["library"],
                row["control"],
                f"{row['gain']:+.4f} bits, {row['low']:+.4f} to {row['high']:+.4f}",
            )


if __name__ == "__main__":
    main()
