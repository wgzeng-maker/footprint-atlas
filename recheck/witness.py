"""Jointly attainable error limits on a different target, all reference rows."""

import argparse
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from patches.tables import data, emit, require
from .audit import OUT

UNIT = 10**7


def observations():
    for r in data(OUT.parent.parent / "footprint_atlas/mouse.csv.gz"):
        pos = list(map(int, r["sites"].split("|")))
        table = np.frombuffer(bytes.fromhex(r["calls"]), np.uint8).reshape(
            int(r["rows"]), -1
        )
        require(
            table.shape[1] == len(pos) == len(set(pos)) and table.max() <= 2,
            "Invalid original calls",
        )
        yield r["window"], {p: table[:, j].astype(int) - 1 for j, p in enumerate(pos)}


def fixed(q):
    value = Decimal(q) * UNIT
    require(
        0 <= value <= UNIT and int(value) == value, "Expected a seven-place prediction"
    )
    return int(value)


def targets():
    by = defaultdict(dict)
    for r in data(OUT / "calibrated.csv.gz"):
        pair = int(r["left"]), int(r["right"])
        group = by[int(r["draws"]), r["window"]]
        require(pair not in group, "Duplicate pairing")
        group[pair] = fixed(r["margins"]), fixed(r["paired"])
    return by


def cut(a, b, s):
    """Require the response to be above both fixed predictions, or below both."""
    require(s in (-1, 1), "Use a direction")
    if a == b:
        return 0, 0
    high = (b > a) == (s == 1)
    return (1, max(a, b)) if high else (-1, min(a, b))


def solve(calls, targets, s, *, quotas=None, thresholds=None, spans=None):
    """Find one assignment. A cell always has the same variable across incident edges."""
    unknowns = {
        (p, j): ix
        for ix, (p, j) in enumerate(
            (p, int(j))
            for p, col in sorted(calls.items())
            for j in np.flatnonzero(col < 0)
        )
    }
    index = len(unknowns)
    row = []
    col = []
    values = []
    lower = []

    def constraint(terms, rhs):
        for i, v in terms:
            row.append(len(lower))
            col.append(i)
            values.append(float(v))
        lower.append(float(rhs))

    if quotas is not None:
        for p, h in calls.items():
            cells = [(unknowns[p, int(i)], 1) for i in np.flatnonzero(h < 0)]
            constraint(cells, quotas[p])
            constraint([(k, -1) for k, v in cells], -quotas[p])
    for (p, q), (a, b) in targets.items():
        direction, d = cut(a, b, s)
        if not direction:
            continue
        coef = -direction * d / UNIT if thresholds is None else 0
        if spans is not None and thresholds is None:
            coef = -direction * float(spans[p, q][1])
        lhs = []
        constant = 0 if thresholds is None else -direction * thresholds[p, q]
        for j, (x, y) in enumerate(zip(calls[p], calls[q], strict=True)):
            if spans is not None and not spans[p, q][0][j]:
                continue
            if x == 0:
                continue
            if x == 1:
                constant += coef
            elif coef:
                lhs.append((unknowns[p, j], coef))
            if y == 0:
                continue
            if x == y == 1:
                constant += direction
            elif x == 1:
                lhs.append((unknowns[q, j], direction))
            elif y == 1:
                lhs.append((unknowns[p, j], direction))
            else:
                u, v = unknowns[p, j], unknowns[q, j]
                w = index
                index += 1
                # The continuous slack may stand in for the binary product.
                # In an increasing inequality w<=x,y suffices. In the reverse
                # inequality require w>=x+y-1. Both include the true product.
                if direction > 0:
                    constraint([(u, 1), (w, -1)], 0)
                    constraint([(v, 1), (w, -1)], 0)
                else:
                    constraint([(w, 1), (u, -1), (v, -1)], -1)
                lhs.append((w, direction))
        constraint(lhs, -constant)
    if index == 0:
        return calls
    bounds = Bounds(np.zeros(index), np.ones(index))
    a = coo_matrix((values, (row, col)), shape=(len(lower), index)).tocsr()
    status = milp(
        np.zeros(index),
        integrality=np.arange(index) < len(unknowns),
        bounds=bounds,
        constraints=LinearConstraint(a, np.array(lower), np.inf),
        options={"time_limit": 2.0 if quotas is not None else 8.0},
    )
    if status.x is None:
        return None
    filled = {k: v.copy() for k, v in calls.items()}
    for (p, j), i in unknowns.items():
        filled[p][j] = round(status.x[i])
    return filled


def check_calls(given, answer):
    """Ignore all solver auxiliaries. Check every original call and all losses exactly."""
    for p, h in given.items():
        require(
            len(answer[p]) == len(h)
            and all(
                b in (0, 1) and (a == -1 or a == b)
                for a, b in zip(h, answer[p], strict=True)
            ),
            "Changed observation",
        )


def confirm(given, answer, targets, sign):
    check_calls(given, answer)
    total = 0
    for (p, q), (a, b) in targets.items():
        n = sum(map(int, answer[p]))
        d = sum(int(x) * int(y) for x, y in zip(answer[p], answer[q], strict=True))
        require(
            n > 0
            and abs(n * a - d * UNIT) - abs(n * b - d * UNIT) == sign * n * abs(a - b),
            "Endpoint not attained",
        )
        total += abs(a - b)
    return total


def run():
    obs = dict(observations())
    by = targets()
    for (count, w), pairs in sorted(by.items()):
        keep = sorted({p for pair in pairs for p in pair})
        x = {p: obs[w][p] for p in keep}
        for sign in (-1, 1):
            sol = solve(x, pairs, sign)
            if sol is None:
                print("Unresolved", count, w, sign, flush=True)
                yield None
                continue
            amount = confirm(x, sol, pairs, sign)
            yield dict(
                draws=count,
                window=w,
                sign=sign,
                sites=len(x),
                pairs=len(pairs),
                rows=len(x[keep[0]]),
                blanks=sum(int((v < 0).sum()) for v in x.values()),
                gain_units=sign * amount,
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    rows = list(run())
    require(all(rows), "No simultaneous witness for one or more windows")
    for count, s in product((192, 128), (-1, 1)):
        h = [r for r in rows if (r["draws"], r["sign"]) == (count, s)]
        n = sum(r["pairs"] for r in h)
        require(n == 275 and len(h) == 82, "Wrong comparison count")
        print(count, s, n, float(F(sum(r["gain_units"] for r in h) * 100, UNIT * n)))
    emit("witness.csv", rows, a.write, OUT)


if __name__ == "__main__":
    main()
