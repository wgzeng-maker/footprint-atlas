"""Cross-predict changes at fixed marginal mark frequencies in real reporters."""

import argparse

import numpy as np
from footprint_atlas.mark_links import overlap
from patches.tables import require
from . import compare, pairs

METHODS = (
    "independent",
    "unchanged",
    "transfer",
    "pooled",
    "update",
    "average_update",
    "repeat",
    "shuffle",
)


def training(source, ref):
    """Use only tables from another replicate. Work on natural log odds."""
    f = source.before.log_odds
    g = source.after.log_odds
    a = ref.before.log_odds
    b = ref.after.log_odds
    return dict(
        independent=(0.0, 0.0),
        unchanged=(a, a),
        transfer=(f, g),
        pooled=(f.mean(), g.mean()),
        update=(a, a + g - f),
        average_update=(a, a + (g - f).mean()),
        repeat=(a, b),
    )


def predict(models, x0, y0, x1, y1):
    """No target joint counts enter this prediction."""
    u, v = (
        np.stack([np.broadcast_to(h, x0.shape) for h in component])
        for component in zip(*models.values(), strict=True)
    )
    return overlap(x1, y1, v) - overlap(x0, y0, u)


def assess(target, source, ref):
    a = target.before
    b = target.after
    kwargs = (a.x, a.y, b.x, b.y)
    models = training(source, ref)
    pred = predict(models, *kwargs)
    h0, h1 = source.before.log_odds, source.after.log_odds
    # Average over all assignments of the nine source contrasts, keeping
    # the type and order of the links within each contrast unchanged.
    shuffled = overlap(b.x, b.y, h1[:, None, :]) - overlap(a.x, a.y, h0[:, None, :])
    observed = b.z - a.z
    for i, name in enumerate(METHODS):
        values = shuffled if name == "shuffle" else pred[[i]]
        err = 100 * (values - observed)
        for k in range(9):
            yield dict(
                slot=k + 1,
                model=name,
                links=observed.shape[1],
                observed=float(observed[k].mean()),
                predicted=float(values[:, k].mean()),
                mse=float((err[:, k] ** 2).mean()),
                mae=float(abs(err[:, k]).mean()),
            )


def losses(panels, role):
    groups = {k: compare.read_slots(panels, k, role) for k in compare.settings()}
    for key, target in groups.items():
        s, t, r, m, b = key
        source = groups[s, t, 3 - r, m, 3 - b]
        ref = groups[s, t, 3 - r, m, b]
        for score in assess(target, source, ref):
            yield dict(**compare.describe(key), role=role, **score)


def output(name, rows, write):
    from reuse.analysis import pretty
    from patches.tables import emit

    emit(name, map(pretty, rows), write, pairs.OUT)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    panels = pairs.load()
    rows = [r for k in compare.settings() for r in compare.rank_all(panels, k)]
    require(
        len(rows) == 864 and all(r["slots"] == 9 for r in rows), "Incomplete contrasts"
    )
    output("steps.csv.gz", rows, write)
    for name in compare.ROLES:
        output(name + ".csv.gz", losses(panels, name), write)


if __name__ == "__main__":
    main()
