"""Lock three coordinates on a pilot, then test only independent measurements."""

from fractions import Fraction
from pathlib import Path
from math import comb, gcd
import numpy as np
from .core import scan, check, cell_counts

if (Path(__file__).parent / "_engine").is_dir():
    from ._engine.replication.conditional import Test, condition, combine
else:
    from replication.conditional import Test, condition, combine

QUESTIONS = ("site", "agreement", "association")


def nominate(p, x, y):
    """The positional choice and direction can never inspect the check sample."""
    check(
        x.ndim == 2
        and x.shape == y.shape
        and len(x) > 0
        and x.shape[1] == len(p)
        and len(p) >= 2,
        "Need matched pilot dimensions",
    )
    check(
        (np.diff(p) > 0).all()
        and np.isin(x, (0, 1)).all()
        and np.isin(y, (0, 1)).all(),
        "Nominations need an ordered, complete pilot grid",
    )
    early = scan(x, y, np.triu_indices(len(p), 1))
    k = int(abs(early.profile).argmax())
    yield dict(
        question="site",
        left=int(p[k]),
        right=None,
        signal=int(early.profile[k]),
        n=len(x),
    )
    # In the declared follow-up, ties use |agreement| then coordinates only.
    # The historical Scan.best also prefers a smaller endpoint at a final tie.
    surplus = early.surplus
    tied = np.flatnonzero(surplus == surplus.max())
    selected = int(tied[abs(early.same[tied]).argmax()])
    for question, idx in (
        ("agreement", int(abs(early.same).argmax())),
        ("association", selected),
    ):
        i, j = early.ij[0][idx], early.ij[1][idx]
        yield dict(
            question=question,
            left=int(p[i]),
            right=int(p[j]),
            signal=int(early.same[idx]),
            n=len(x),
        )


def cells_at(sites, rows, choice):
    """The final two counts are structural zeros for a single site."""
    coords = [choice["left"]]
    if choice["right"] is not None:
        coords.append(choice["right"])
    ix = np.searchsorted(sites, coords)
    check(
        (ix < len(sites)).all() and np.array_equal(sites[ix], coords),
        "Chosen sites absent",
    )
    values = rows[:, ix]
    values = values[(values >= 0).all(1)]
    if len(coords) == 1:
        return tuple(map(int, np.bincount(values[:, 0], minlength=2))) + (0, 0)
    return tuple(map(int, cell_counts(values, 0, 1)))


def equality(n, m, x, y):
    """Alt successes conditional on the two sample sizes and pooled successes."""
    check(0 <= x <= n and 0 <= y <= m, "Invalid counts")
    lo = max(0, x + y - n)
    hi = min(m, x + y)
    law = tuple(comb(m, k) * comb(n, x + y - k) for k in range(lo, hi + 1))
    g = gcd(*law)
    return Test(lo, tuple(i // g for i in law), y - lo)


def test_counts(question, x, y):
    check(question in QUESTIONS, "Unknown hypothesis")
    check(
        len(x) == len(y) == 4 and all(type(i) is int and i >= 0 for i in (*x, *y)),
        "Invalid table",
    )
    if question == "association":
        return condition(x, y)
    if question == "agreement":
        return equality(sum(x), sum(y), x[0] + x[3], y[0] + y[3])
    check(not any(x[2:] + y[2:]), "Unexpected cells for a single site")
    return equality(sum(x), sum(y), x[1], y[1])


def direction_test(trials, signal):
    """Return an oriented conditional law, including neutral or fixed cases."""
    if not signal or not trials:
        return Test(0, (1,), 0)
    return combine((t, 1 if signal > 0 else -1) for t in trials)


def score(trial, family):
    check(family > 0, "Empty test family")
    return dict(
        variable=trial.variable,
        win=trial.direction > 0,
        p=float(trial.tail(1)),
        best=float(trial.tail(1, best=True)),
        adjusted=float(min(Fraction(1), family * trial.tail(1))),
        attainable=trial.tail(1, best=True) * family <= Fraction(1, 20),
        passes=trial.tail(1) * family <= Fraction(1, 20),
    )


def strict_win(trial):
    """Collapse the exact law to the event count > conditional mean."""
    if not trial.variable:
        return Test(0, (1,), 0)
    cut = int(trial.expected - trial.low) + 1
    below = sum(trial.coefficient[:cut])
    above = trial.scale - below
    d = gcd(below, above)
    return Test(0, (below // d, above // d), int(trial.direction > 0))


def certify(w, tag, cfg, family):
    """Optional checks at preselected sites. No new sequencing or inference."""
    from .design import grid

    group = grid(w, tag, cfg)
    early = group.rows(w, tag, slice(64))
    validation = group.rows(w, tag, measured=True)
    if (
        group.blocked
        or min(map(len, early)) < 64
        or len(group.retained) < 2
        or any((x < 0).any() for x in early)
    ):
        return []
    if not min(map(len, validation)) or np.array_equal(*validation):
        return []
    results = []
    for choice in nominate(group.retained, *early):
        a, b = [cells_at(group.retained, x, choice) for x in validation]
        t = test_counts(choice["question"], a, b)
        oriented = direction_test([t], choice["signal"])
        results.append(
            dict(
                choice,
                **score(oriented, family),
                family=family,
                wt=list(a),
                alt=list(b),
            )
        )
    return results


def assess(w, tag, cfg, family):
    """Provide a reason for every attempted check, including impossible ones.

    These are guardrails against common mistakes, never proof of independence.
    Insufficient measurements never change the size of the declared family.
    """
    from .design import grid

    g = grid(w, tag, cfg)
    pilot = g.rows(w, tag, slice(64))
    measured = g.rows(w, tag, measured=True)
    if g.blocked:
        return {"status": "grid_changed", "tests": []}
    if (
        len(g.retained) < 2
        or min(map(len, pilot)) < 64
        or any((x < 0).any() for x in pilot)
    ):
        return {"status": "incomplete_pilot", "tests": []}
    if not min(map(len, measured)):
        return {"status": "missing_version", "tests": []}
    if np.array_equal(*measured):
        return {"status": "identical_versions", "tests": []}
    for calls in measured:
        for draws in g.rows(w, tag):
            if len(calls) >= 5 and any(
                np.array_equal(calls, draws[i : i + len(calls)]) for i in (0, 64, 128)
            ):
                return {"status": "matches_predictions", "tests": []}
    results = certify(w, tag, cfg, family)
    for r in results:
        status = (
            "no_pilot_direction"
            if not r["signal"]
            else "no_joint_readings"
            if not min(sum(r["wt"]), sum(r["alt"]))
            else "fixed_margins"
            if not r["variable"]
            else "tested"
        )
        r["status"] = status
        if status != "tested":
            r.update(
                p=None,
                adjusted=None,
                best=None,
                passes=False,
                attainable=False,
                win=None,
            )
    return {
        "status": "available"
        if any(r["status"] == "tested" for r in results)
        else "uninformative",
        "tests": results,
    }
