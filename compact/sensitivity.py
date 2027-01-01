"""Exact rank reversal threshold under a common limit on disagreement with readable rows."""

import argparse
from fractions import Fraction as F
from functools import reduce
from math import ceil, floor, lcm
from operator import or_
from statistics import mean

from .originals import panels
from .study import OUT
from triage.flags import emit, require


def allowance(e, bias, rounded):
    if not rounded or not e.missing:
        return bias
    return max(bias, e.hidden_bias(round(e.y * e.missing)))


def intervals(w, bias, rounded=False):
    """Allowed number agreeing on rows missing at least one call at this pair."""
    result = []
    for e in w.links:
        t = allowance(e, bias, rounded)
        result.append(
            (
                max(0, ceil((e.y - t) * e.missing)),
                min(e.missing, floor((e.y + t) * e.missing)),
            )
        )
    return result


def ideal(w, bias, sign, rounded=False):
    """Optimistic score. This relaxation may use incompatible values at shared sites."""
    ranges = intervals(w, bias, rounded)
    require(all(a <= b for a, b in ranges), "Impossible marginal")
    return w.delta(
        [
            b if sign * (e.independent - e.paired) > 0 else a
            for e, (a, b) in zip(w.links, ranges, strict=True)
        ]
    )


def vectors(w):
    """Factor out bits free to vary independently on each row. No approximation."""
    fs = [[] for _ in w.links]
    options = []
    coupled = []
    for choices, n in sorted(w.groups.items()):
        bits = set(choices)
        free = 0
        for j, slots in enumerate(fs):
            flag = 1 << j
            if all((z ^ flag) in bits for z in bits):
                free |= flag
                slots.extend(range(len(options), len(options) + n))
        group = sorted({z & ~free for z in choices})
        require(len(group) * (1 << free.bit_count()) == len(choices), "Free bit error")
        for _ in range(n):
            if len(group) > 1 or group[0]:
                coupled.append((len(options), group))
            options.append(choices)
    # Rows with few options and strongly coupled bits first. The saved displays
    # have at most six pairs. Most molecular constraints disappear at this step.
    coupled.sort(key=lambda r: (len(r[1]), -reduce(or_, r[1]).bit_count(), r[1]))
    return fs, coupled, options


def optimize(w, bias, sign, rounded=False):
    """Return attainable extremum, edge counts and a full choice on every row.

    sign=1 maximizes paired error minus independent error, sign=-1 minimizes.
    """
    limits = intervals(w, bias, rounded)
    if any(a > b for a, b in limits):
        return None
    fs, rows, options = vectors(w)
    coeff = [sign * (e.independent - e.paired) / e.n for e in w.links]
    norm = lcm(*(v.denominator for v in coeff))
    coef = [int(v * norm) for v in coeff]
    k = len(coef)
    slots = range(k)
    bits = {z: tuple((z >> j) & 1 for j in slots) for _, opts in rows for z in opts}

    def value(v):
        return sum(coef[j] * v[j] for j in slots)

    # Bounds on the count still available at each level, ignoring correlations.
    lo = [[0] * k for _ in range(len(rows) + 1)]
    hi = [[0] * k for _ in range(len(rows) + 1)]
    hi[-1] = list(map(len, fs))
    for t in range(len(rows) - 1, -1, -1):
        seq = rows[t][1]
        for j in slots:
            lo[t][j] = lo[t + 1][j] + min(bits[z][j] for z in seq)
            hi[t][j] = hi[t + 1][j] + max(bits[z][j] for z in seq)
    require(
        all(hi[0][j] == e.missing for j, e in enumerate(w.links)),
        "Missing depths changed",
    )
    best = None
    solution = None
    seen = set()
    path = []

    def search(t, current):
        nonlocal best, solution
        if (t, current) in seen:
            return
        seen.add((t, current))
        target = []
        for j, (a, b) in enumerate(limits):
            x = max(a, current[j] + lo[t][j])
            y = min(b, current[j] + hi[t][j])
            if x > y:
                return
            target.append(y if coef[j] > 0 else x)
        bound = value(target)
        if best is not None and best >= bound:
            return
        if t == len(rows):
            best = bound
            solution = tuple(target), current, tuple(path)
            return
        # First seek agreement with the unconstrained optimum. Still visit every
        # remaining feasible state that could improve the incumbent.
        for z in sorted(rows[t][1], key=lambda z: -value(bits[z])):
            nxt = tuple(current[j] + bits[z][j] for j in slots)
            path.append(z)
            search(t + 1, nxt)
            path.pop()
            if best == bound:
                return

    search(0, (0,) * k)
    if not solution:
        return None
    v, c, choice = solution
    assignment = [0] * len(options)
    for (idx, _), mask in zip(rows, choice, strict=True):
        assignment[idx] = mask
    for j in slots:
        require(0 <= v[j] - c[j] <= len(fs[j]), "Free capacity")
        for idx in fs[j][: v[j] - c[j]]:
            assignment[idx] |= 1 << j
    # Verify the witness using the original sets *before* factoring, and use
    # exact frequencies again for the reported error difference.
    require(
        all(m in allowed for m, allowed in zip(assignment, options, strict=True)),
        "Conflicting molecule assignments",
    )
    require(
        all(
            sum((mask >> j) & 1 for mask in assignment) == v[j]
            and w.links[j].hidden_bias(v[j]) <= allowance(w.links[j], bias, rounded)
            for j in slots
        ),
        "Invalid witness count or bias",
    )
    return w.delta(v), v, assignment


def breakpoints(windows):
    by = [
        [e.hidden_bias(z) for z in range(e.missing + 1)]
        for w in windows
        for e in w.links
    ]
    lowest = max(min(row) for row in by)
    return sorted({x for row in by for x in row if x >= lowest})


def first(steps, criterion):
    if not criterion(steps[-1]):
        return None
    i, j = -1, len(steps) - 1
    while j - i > 1:
        k = (i + j) // 2
        if criterion(steps[k]):
            j = k
        else:
            i = k
    return j


def one(windows, bias, sign, rounded=False):
    scores = [optimize(w, bias, sign, rounded) for w in windows]
    require(all(scores), "No joint assignment at this bias")
    return mean(q[0] for q in scores), [v for _, v, _ in scores]


def run(write=False):
    windows = [w for d, w in panels() if d == 64]
    readable = mean(mean(e.delta(e.y) for e in w.links) for w in windows)
    require(readable < 0, "Expected paired advantage on readable rows")
    steps = breakpoints(windows)
    idx = first(steps, lambda t: sum(ideal(w, t, 1) for w in windows) >= 0)
    require(idx is not None and idx > 0, "No interior threshold")
    # Prove sharpness by construction. Fail closed on a gap between the box
    # relaxation and what shared molecule-level assignments actually allow.
    cross = steps[idx]
    require(one(windows, cross, 1)[0] >= 0, "No joint witness for relaxed threshold")
    require(
        sum(ideal(w, steps[idx - 1], 1) for w in windows) < 0, "Invalid predecessor"
    )
    labels = [
        ("floor", steps[0]),
        ("five", F(1, 20)),
        ("ten", F(1, 10)),
        ("previous", steps[idx - 1]),
        ("tie", cross),
        ("twenty", F(1, 5)),
        ("unrestricted", F(1)),
    ]
    record(windows, labels, write)


def record(windows, labels, write, prefix=""):
    readable = mean(mean(e.delta(e.y) for e in w.links) for w in windows)
    summary = []
    witnesses = []
    for label, t in labels:
        rounded = label == "five_rounded"
        left, m = one(windows, t, -1, rounded)
        right, b = one(windows, t, 1, rounded)
        low = mean(ideal(w, t, -1, rounded) for w in windows)
        high = mean(ideal(w, t, 1, rounded) for w in windows)
        require(low <= left <= right <= high, "Bound error")
        if t == 1:
            require(
                (left, right)
                == tuple(map(mean, zip(*(w.extremes() for w in windows), strict=True))),
                "Unrestricted check",
            )
        vals = [readable, left, right, low, high]
        summary.append(
            dict(
                scenario=label,
                limit=str(t),
                limit_pp=f"{float(t * 100):.9f}",
                **{
                    k: f"{float(y * 10000):.9f}"
                    for k, y in zip(
                        ("readable", "minimum", "maximum", "box_min", "box_max"),
                        vals,
                        strict=True,
                    )
                },
            )
        )
        for w, lo, hi in zip(windows, m, b, strict=True):
            for e, x, u in zip(w.links, lo, hi, strict=True):
                witnesses.append(
                    dict(
                        scenario=label,
                        window=w.key,
                        left=e.i,
                        right=e.j,
                        unreadable=e.missing,
                        minimum_agree=x,
                        maximum_agree=u,
                    )
                )
    emit(prefix + "sensitivity.csv", summary, write, OUT)
    emit(prefix + "assignments.csv", witnesses, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
