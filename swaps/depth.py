"""Fixed-margin resolution and a worst-case bound on misclassified reporter rows."""

from fractions import Fraction as F
from itertools import product
from math import prod, lcm
import argparse

from footprint_atlas import odds_change as test
from patches.tables import data, emit, require
from . import audit, links

FOLDS = (2, 4, 8)


def resolution(x, y, family):
    """Power at fixed margins for a ratio of odds ratios equal to 2, 4 or 8.

    With conditional null weights w[j], weighting by fold**j results in
    the conditional law at an increase by that factor. Reverse to decrease.
    A tail includes the realised count, with no randomization or mid-p.
    """
    weights = [w for k, w in test.pair_weights(x, y)]
    total = sum(weights)
    threshold = total // (40 * family)
    for sign, w in ((1, weights), (-1, list(reversed(weights)))):
        cum = 0
        cut = len(w)
        while cut and cum + w[cut - 1] <= threshold:
            cut -= 1
            cum += w[cut]
        for fold in FOLDS:
            shift = fold.bit_length() - 1
            high = sum(w[j] << (shift * j) for j in range(cut, len(w)))
            low = sum(w[j] << (shift * j) for j in range(cut))
            yield (sign, fold), high / (high + low)


def assess(tables, item, view):
    values = []
    for desc, a, b in links.samples(tables, item, links.PRIMARY, view):
        x, y = audit.ledger(a)[:4], audit.ledger(b)[:4]
        values.append(dict(resolution(x, y, links.FAMILY)))
    for sign, fold in product((1, -1), FOLDS):
        v = [r[sign, fold] for r in values]
        yield dict(
            **links.design(item),
            view=view,
            sign=sign,
            fold=fold,
            main1=links.fmt(v[0]),
            main2=links.fmt(v[1]),
            control1=links.fmt(v[2]),
            control2=links.fmt(v[3]),
            upper=links.fmt(min(v)),
            independent=links.fmt(prod(v)),
        )


def word(numbers):
    return "|".join(str(n) for n in numbers)


def sensitivities(tables, item, sign):
    for z, a, b in links.samples(
        tables, item, (*links.PRIMARY, *links.CHECKS), "gapped"
    ):
        left, right = audit.ledger(a), audit.ledger(b)
        hit = test.tipping(left, right, sign, links.FAMILY)
        m, n = sum(left), sum(right)
        lower = None
        if hit.rate:
            q = hit.rate - F(1, lcm(m, n))
            old = test.witness(left, right, sign, q)
            require(40 * links.FAMILY * old.p <= 1, "Not the first budget")
            lower = links.probability(old.p)
        require(40 * links.FAMILY * hit.p > 1, "Supposed tipping point has not failed")
        yield dict(
            **z,
            sign=sign,
            before=m,
            after=n,
            cells_before=word(left),
            cells_after=word(right),
            rate=links.fmt(float(hit.rate)),
            exact=str(hit.rate),
            errors_before=hit.budgets[0],
            errors_after=hit.budgets[1],
            one_percent=hit.rate > F(1, 100),
            two_percent=hit.rate > F(1, 50),
            last_p=lower,
            first_failure_p=links.probability(hit.p),
            witness_before=word(hit.before),
            witness_after=word(hit.after),
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    source = audit.local()
    keep = {
        (r["background"], int(r["slot"]), int(r["target"])): int(r["gapped"])
        for r in data(audit.OUT / "edges.csv")
        if r["pass_both"] == "True"
    }
    require(keep == {("1", 9, 9): -1}, "Revisit the exploratory follow-up")
    scores = []
    for item in links.ALL:
        for view in audit.VIEWS if item in keep else ("gapped",):
            scores.extend(assess(source, item, view))
    emit("resolution.csv.gz", scores, write, audit.OUT)
    rows = [q for k, sign in keep.items() for q in sensitivities(source, k, sign)]
    emit("fragility.csv", rows, write, audit.OUT)


if __name__ == "__main__":
    main()
