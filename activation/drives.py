"""Exploratory kinetic checks specified after the primary forecast was scored."""

from itertools import product

import numpy as np

from .forecast import ID, split, two_rates
from .measures import REPS, SITES, BACKGROUNDS
from .score import outcome

DRIVES = ("mean", "any_ind", "any", "ind2", "pair2")


def alternative(obs, panel):
    """Hold current binding fixed. Compare different inputs to the opening rate."""
    out = []
    for g, rep in product(BACKGROUNDS, REPS):
        bgs, reps = split(panel, g, rep)
        train = [obs["main", b, n, r, 120] for b, n, r in product(bgs, SITES, reps)]
        y = np.array([obs["main", row.bg, row.n, row.rep, 480].p for row in train])
        test = [obs[panel, g, n, rep, 120] for n in SITES]
        values = {k: two_rates(train, y, test, 480, drive=k)[0] for k in DRIVES}
        for i, n in enumerate(SITES):
            ident = (panel, g, n, rep, 120, 480)
            out.append(
                dict(zip(ID, ident, strict=True)) | {k: v[i] for k, v in values.items()}
            )
    return out


def evaluate(obs, rows):
    out = []
    for bg in ("all", *BACKGROUNDS):
        subset = [r for r in rows if bg == "all" or r["bg"] == bg]
        errors = np.array([[r[k] - outcome(obs, r) for k in DRIVES] for r in subset])
        out.append(
            dict(
                panel=rows[0]["panel"],
                bg=bg,
                rows=len(subset),
                **{
                    k + "_mae_pp": m
                    for k, m in zip(DRIVES, 100 * abs(errors).mean(axis=0), strict=True)
                },
            )
        )
    return out
