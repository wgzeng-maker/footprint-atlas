"""Jointly check gains using only molecules with evidence spanning both positions."""

from fractions import Fraction as F
import argparse
from itertools import product

from footprint_atlas.pair_evidence import ranges
from patches.tables import emit, require
from . import same, witness
from .audit import OUT


def design(obs, group, s):
    spans = {}
    goals = {}
    for (p, q), (a, b) in group.items():
        keep = same.spanning(obs, p, q)
        h = same.ledger(obs[p][keep], obs[q][keep])
        iv = ranges(h)[1][1]
        _, d = witness.cut(a, b, s)
        cutoff = F(d, witness.UNIT)
        spans[p, q] = (keep, min(iv[1], max(iv[0], cutoff)))
        goals[p, q] = same.limits(iv, a, b)[int(s > 0)]
    return spans, goals


def check(obs, group, s):
    active = {p: obs[p] for p in sorted({i for pair in group for i in pair})}
    spans, goals = design(obs, group, s)
    opposite = design(obs, group, -s)[1]
    ordered = sorted(group, key=lambda k: (-abs(goals[k] - opposite[k]), k))
    selected = {}
    fill = None

    # Try to hit all the individual endpoints at once. On failure bisect,
    # keeping guaranteed large gains first. Never assume the unchosen pairs
    # take any particular label. Their worst legal loss is charged in full.
    def include(keys):
        nonlocal fill
        trial = {**selected, **{k: group[k] for k in keys}}
        proposal = witness.solve(active, trial, s, spans=spans)
        if proposal is not None:
            fill = proposal
            selected.update(trial)
        elif len(keys) > 1:
            mid = len(keys) // 2
            include(keys[:mid])
            include(keys[mid:])

    include(ordered)
    require(fill is not None, "Unable to assign even one pair")
    witness.check_calls(active, fill)
    total = F(0)
    for (p, q), (a, b) in group.items():
        keep = spans[p, q][0]
        x, y = fill[p][keep], fill[q][keep]
        n = int(x.sum())
        require(n > 0, "Undefined left group")
        value = same.gain(F(int(x @ y), n), a, b)
        if (p, q) in selected:
            require(value == goals[p, q], "Span endpoint not reached")
        require(s * opposite[p, q] <= s * value <= s * goals[p, q], "Outside bounds")
        total += value
    guaranteed = sum(goals[k] if k in selected else opposite[k] for k in group)
    require(s * total >= s * guaranteed, "Guarantee not reached")
    return dict(
        certified=len(selected), outer_sum=sum(goals.values()), guarantee_sum=guaranteed
    )


def records():
    obs = dict(witness.observations())
    for (count, w), group in sorted(witness.targets().items()):
        for s in (-1, 1):
            yield dict(
                draws=count,
                window=w,
                sign=s,
                pairs=len(group),
                **check(obs[w], group, s),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    rows = list(records())
    for count, s in product((192, 128), (-1, 1)):
        batch = [r for r in rows if (r["draws"], r["sign"]) == (count, s)]
        n = sum(r["pairs"] for r in batch)
        require(n == 275 and len(batch) == 82, "Unexpected comparison count")
        inner = sum(r["guarantee_sum"] for r in batch) / n
        outer = sum(r["outer_sum"] for r in batch) / n
        require(0 < s * inner <= s * outer, "Missing proof of sign")
        print(
            count, s, n, sum(r["certified"] for r in batch), float(inner), float(outer)
        )
    emit("span.csv", same.packed(rows), a.write, OUT)


if __name__ == "__main__":
    main()
