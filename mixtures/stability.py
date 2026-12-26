"""Check what changes when labels are compressed or a recorded mark is wrong."""

import argparse
from collections import Counter
import csv
from itertools import accumulate, product
from math import log
import numpy as np

from activation.extract import require
from activation.tables import table
from exposure import panel_reads
from footprint_atlas import completions as c
from . import matched as m, partial, time_reads, time_source
from .select import RESULTS


def optimal(budget, gains):
    """Minimum number of calls to remove a positive net excess of pairs.

    A read can change its outcome once, paying either one or two marks.
    For each number of two-mark reads take the largest possible gains,
    then fill the remaining deficit with the best one-mark reads.
    """
    if budget <= 0:
        return 0, 0, 0

    def prefix(cost):
        yield 0
        yield from accumulate(
            val
            for (price, val), n in sorted(gains.items(), reverse=True)
            if price == cost and val > 0
            for _ in range(n)
        )

    one = list(prefix(1))
    i = len(one) - 1
    best = None
    for j, two in enumerate(prefix(2)):
        if best and 2 * j > best[0]:
            break
        if one[i] + two < budget:
            continue
        while i > 0 and one[i - 1] + two >= budget:
            i -= 1
        choice = (i + 2 * j, i, j)
        if best is None or choice < best:
            best = choice
    require(best is not None, "Impossible to eliminate the positive excess")
    return best


def classes(calls, counts, view, early):
    """Keep observed pattern, adverse binary outcome and cost to reduce the shift."""
    labels = m.labels(calls, view)
    prices = np.maximum((calls[:, -3:] == int(early)).sum(1) - 1, 0)
    hist = Counter()
    for x, price, n in zip(labels, prices, counts, strict=True):
        key = "".join("01?"[j] for j in x)
        y = int(not price if early else price > 0)
        hist[key, y, int(price)] += int(n)
    return hist


def summarize(sides, ordered, *, assignment=None):
    """Bound net pairs, a conditional sampling scale and mark errors."""

    def collapse(records):
        raw = Counter()
        for (x, y, _), n in records.items():
            raw[x, str(y)] += n
        return raw

    a, b = map(collapse, sides)
    rows = [(x, y, a[x, y], b[x, y]) for x, y in sorted(a.keys() | b.keys())]
    left, right, _ = c.prepare(rows, ordered=ordered)
    scaled = c.lower_cost(left, right, c.effect_matrix(0, 1))
    net = -(-scaled // c.PARTS)
    record = {}
    target, pairs = c.feasible(left, right, record=record)
    if assignment is not None:
        assignment.update(record)
    require(net <= target, "Net bound")

    def label(x):
        return x.count("1") if ordered else int(x, 2)

    def partner_counts(sample, key):
        """Partner counts under a feasible completion and possible counts per label."""
        attached = Counter()
        potential = Counter()
        for (x, y, _), n in sample.items():
            chosen = record[key][x, y] if "?" in x else x
            attached[label(chosen)] += n
            for j in c.choices(x, ordered):
                potential[j] += n
        return attached, potential

    counts = [
        partner_counts(x, t) for x, t in zip(sides, ("early", "late"), strict=True)
    ]
    actual = Counter()
    upper = Counter()
    squares = 0
    products = 0
    check_net = 0
    check_size = 0
    for i, key in enumerate(("early", "late")):
        given, possible = counts[1 - i]
        own = counts[i][1]
        for (x, y, price), n in sides[i].items():
            chosen = record[key][x, y] if "?" in x else x
            gain = given[label(chosen)]
            options = c.choices(x, ordered)
            best = max(possible[t] for t in options)
            if price:
                upper[price, best] += n
                actual[price, gain] += n
            check_net += (1 if i else -1) * y * gain * n
            check_size += gain * n
            squares += n * best**2
            products += n * max(own[t] * possible[t] for t in options)
    require(
        check_net == target and check_size == 2 * pairs, "Reconstructed pair counts"
    )
    scale = min(squares, products)
    low = optimal(net, upper)[0]
    high, ones, twos = optimal(target, actual)
    require(low <= high and scale > 0, "Stability range")
    exponent = 2 * max(0, net) ** 2 / scale
    return dict(
        net_lower=net,
        net_example=target,
        pairs_example=pairs,
        scale_upper=scale,
        exponent=exponent,
        conditional=int(exponent > log(m.FAMILY / m.ALPHA)),
        tenth=int(exponent > 10 * log(m.FAMILY / m.ALPHA)),
        flips_lower=low,
        flips_example=high,
        ones=ones,
        twos=twos,
    )


def demonstrate(sources, record, result):
    """Construct an explicit changed table at the stated upper limit."""
    rows = []
    counts = {"early": Counter(), "late": Counter()}
    for i, ((x, w), side) in enumerate(zip(sources, ("early", "late"), strict=True)):
        for row, n in zip(x, w, strict=True):
            observed = "".join("01?"[v] for v in row)
            edges = observed[:-3]
            core = observed[-3:].replace("?", str(i))
            y = int(core.count("0") >= 2)
            chosen = record[side][edges, y] if "?" in edges else edges
            counts[side][chosen] += int(n)
            rows.append(
                dict(
                    side=side,
                    observed=observed,
                    count=int(n),
                    edges=chosen,
                    core=core,
                    changed=0,
                    after=core,
                )
            )
    plan = []
    for j, r in enumerate(rows):
        late = r["side"] == "late"
        cost = r["core"].count("0" if late else "1") - 1
        gain = counts["early" if late else "late"][r["edges"]]
        if gain and cost > 0:
            plan.append((-gain, j, cost))
    need = {1: result["ones"], 2: result["twos"]}
    net = result["net_example"]
    for negative, j, cost in sorted(plan):
        if need[cost] > 0:
            r = rows[j]
            k = min(need[cost], r["count"])
            r["changed"] = k
            bit = int(r["side"] == "early")
            r["after"] = r["core"].replace(str(bit), str(1 - bit), cost)
            need[cost] -= k
            net += k * negative
    require(net <= 0 and not sum(need.values()), "Explicit flip budget")
    return rows


def inputs():
    prev = {
        (r["run"], r["method"], r["background"], r["sites"]): r
        for r in time_reads.stored()
    }
    groups = {}
    probes = []
    for r in partial.stored():
        b, k = int(r["background"]), int(r["sites"])
        if not k:
            continue
        s, t, rep, rule = r["series"], int(r["minute"]), int(r["rep"]), r["method"]
        x, w = partial.decode(r, prev[r["run"], rule, str(b), str(k)])
        groups[s, b, k, rep, rule, t] = x, w
        names = [
            f"motif{j + 1}_{side}" for j in range(k) for side in ("left", "right")
        ] + [f"core{p}" for p in time_reads.CORE]
        for j, name in enumerate(names):
            a, bits, gaps = [int(w[x[:, j] == i].sum()) for i in range(3)]
            probes.append(
                dict(
                    series=s,
                    design=f"b{b}_{k}sites",
                    rep=rep,
                    method=rule,
                    minute=t,
                    probe=name,
                    marked=a,
                    unmarked=bits,
                    missing=gaps,
                )
            )
    return groups, probes


def panel():
    groups, probes = inputs()
    with (RESULTS / "consistent.csv").open(encoding="ascii", newline="") as f:
        fixed = {
            (r["series"], r["design"], int(r["rep"]), r["method"], r["view"]): r
            for r in csv.DictReader(f)
            if r["exclude"] == "0"
        }
    output = []
    proof = []
    for s, times in time_source.LEVELS.items():
        for b, k, rep, rule in product(
            range(3), range(5, 9), (1, 2), panel_reads.RULES
        ):
            name = f"b{b}_{k}sites"
            sources = [groups[s, b, k, rep, rule, t] for t in (120, times[-1])]
            calls = sum(int(w @ (x[:, -3:] != 2).sum(1)) for x, w in sources)
            total = sum(int(w.sum()) for x, w in sources)
            resolved = sum(
                int(w @ ((x[:, -3:] == i).sum(1) >= 2))
                for x, w in sources
                for i in (0, 1)
            )
            for view in m.VIEWS:
                sides = [
                    classes(x, w, view, i == 0) for i, (x, w) in enumerate(sources)
                ]
                capture = (s, name, rep, rule, view) == (
                    "main",
                    m.FOCUS,
                    2,
                    "relaxed",
                    "individual",
                )
                record = {}
                result = summarize(
                    sides, view == "count", assignment=record if capture else None
                )
                if capture:
                    proof = demonstrate(sources, record, result)
                old = fixed[s, name, rep, rule, view]
                require(
                    int(old["attained_net"]) == result["net_example"]
                    and int(old["attained_matches"]) == result["pairs_example"],
                    "Different attainable example",
                )
                output.append(
                    dict(
                        series=s,
                        design=name,
                        rep=rep,
                        method=rule,
                        view=view,
                        reads=total,
                        resolved=resolved,
                        called=calls,
                        **result,
                    )
                )
    require(proof, "Missing sensitivity example")
    return output, probes, proof


def compressions():
    with (RESULTS / "matched.csv").open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    index = {
        (r["series"], r["design"], r["rep"], r["method"], r["view"]): r
        for r in rows
        if r["early"] == "120" and int(r["late"]) == time_source.LEVELS[r["series"]][-1]
    }
    for (s, d, rep, rule, view), r in index.items():
        if view == "individual":
            continue
        fine = "both" if view == "count" else "individual"
        q = index[s, d, rep, rule, fine]

        def net(t):
            return int(t["complete_wins"]) - int(t["complete_losses"])

        same = int(q["pairs"])
        extra = int(r["pairs"]) - same
        require(
            extra >= 0
            and abs(net(r) - net(q)) <= extra
            and all(r[x] == q[x] for x in ("early_n", "late_n")),
            "Nested comparisons",
        )
        yield dict(
            series=s,
            design=d,
            rep=rep,
            method=rule,
            coarse=view,
            fine=fine,
            same=same,
            extra=extra,
            retained=same / (same + extra),
            all_effect=net(r) / (same + extra),
            fine_effect=net(q) / same,
            extra_effect=(net(r) - net(q)) / extra if extra else None,
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    scores, probes, proof = panel()
    contrasts = list(compressions())
    require(
        (len(scores), len(probes), len(contrasts)) == (288, 4608, 192),
        "Stability coverage",
    )
    for name, rows in [
        ("stability", scores),
        ("coverage", probes),
        ("compression", contrasts),
        ("promoter_flips", proof),
    ]:
        table(name, rows, args.write, directory=RESULTS)
    for s, view in product(time_source.LEVELS, m.VIEWS):
        rows = [
            r
            for r in scores
            if r["series"] == s and r["view"] == view and r["design"] == m.FOCUS
        ]
        print(
            s,
            view,
            "examples",
            [(r["flips_lower"], r["flips_example"]) for r in rows],
            "conditional",
            sum(r["conditional"] for r in rows),
            "tenth",
            sum(r["tenth"] for r in rows),
        )


if __name__ == "__main__":
    main()
