"""Integrate four forecasts over finite subsets of the additional seed blocks."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod

from footprint_atlas.compact_evidence import product, agreement
from triage.flags import data, emit, unpack, require, OUT as SOURCE
from triage.direct import counts, extras
from .prediction import FORECAST, average
from .study import OUT

SIZES = (1, 2, 4, 8, 12, 16)


def block(x, y):
    # A B C D count the two protected positions on original then edited DNA.
    a, b, c, d = x[2] + x[3], x[1] + x[3], y[2] + y[3], y[1] + y[3]
    z = y[0] + y[3] - x[0] - x[3]
    return a, b, c, d, a + b - c - d, z


@lru_cache(None)
def partitions(degree):
    if not degree:
        return ((),)
    groups = []
    for rest in partitions(degree - 1):
        groups.append((*rest, (degree - 1,)))
        for i in range(len(rest)):
            groups.append((*rest[:i], (*rest[i], degree - 1), *rest[i + 1 :]))
    return tuple(groups)


def moments(blocks):
    """Coefficient j totals terms using exactly j distinct block indices."""

    @lru_cache(None)
    def sums(keys):
        return sum(prod(row[t] for t in keys) for row in blocks)

    @lru_cache(None)
    def distinct(groups):
        if not groups:
            return 1
        a, *rest = groups
        total = sums(a) * distinct(tuple(rest))
        for k, b in enumerate(rest):
            joined = tuple(sorted(a + b))
            total -= distinct(tuple(sorted(rest[:k] + [joined] + rest[k + 1 :])))
        return total

    def terms(cols):
        result = Counter()
        for pi in partitions(len(cols)):
            groups = tuple(sorted(tuple(cols[j] for j in cell) for cell in pi))
            result[len(groups)] += distinct(groups)
        return result

    # Polynomials 1, L, Q and Z in the training subset totals.
    poly = [[(1, ())], [(1, (4,))], [(1, (2, 3)), (-1, (0, 1))], [(1, (5,))]]
    matrix = []
    for i, left in enumerate(poly):
        for j, right in enumerate(poly[: i + 1]):
            coefficients = Counter()
            for u, a in left:
                for v, b in right:
                    for k, n in terms(tuple(sorted(a + b))).items():
                        coefficients[k] += u * v * n
            matrix.append((i, j, tuple(coefficients.items())))
    sums.cache_clear()
    distinct.cache_clear()
    return matrix


def integrate(blocks, sizes=SIZES, depth=16):
    count = len(blocks)
    total = sum(r[5] for r in blocks)
    coef = moments(blocks)
    for k in sizes:
        require(0 < k < count, "Train and test must be nonempty")
        num = comb(count, k)
        n, m = k * depth, (count - k) * depth
        entries = [
            (
                i,
                j,
                (1 if i == j else 2)
                * sum(v * comb(count - h, k - h) for h, v in terms if h <= k),
            )
            for i, j, terms in coef
        ]
        # Numerators of each prediction error on denominator n²m.
        c = -(n * n) * total
        zero = (c, 0, 0, n * n)
        ind = (c, n * m, 2 * m, n * n)
        pair = (c, 0, 0, n * (m + n))
        mix = tuple(x + y for x, y in zip(ind, pair))

        def error(v):
            value = sum(v[i] * v[j] * term for i, j, term in entries)
            require(value >= 0, "Squared error cannot be negative")
            return F(value, num * (n * n * m) ** 2)

        yield k, (error(zero), error(ind), error(pair), error(mix) / 4)


def inputs():
    raw = unpack()
    more = extras(raw)
    selected = {
        (r["edit"], int(r["left"]), int(r["right"])) for r in data(OUT / "extra.csv")
    }
    for r in data(SOURCE / "pairs.csv.gz"):
        edit = r["edit"]
        w, t = edit.split("-")
        if (w, t) not in more or (w, "WT") not in more:
            continue
        i, j = int(r["left"]), int(r["right"])
        require(min(more[w, u][0] for u in ("WT", t)) >= 320, "Incomparable rows")
        x, y = [counts(raw[w][u], i, j, 64, 128) for u in ("WT", t)]
        a, b = [more[w, u][1] for u in ("WT", t)]
        blocks = [
            block(counts(a, i, j, offset, 16), counts(b, i, j, offset, 16))
            for offset in range(0, 320, 16)
        ]
        held = F(sum(z[-1] for z in blocks), 320)
        pair = agreement(y)[0] - agreement(x)[0]
        ind = product(y) - product(x)
        original = tuple((z - held) ** 2 for z in (F(0), ind, pair, (ind + pair) / 2))
        yield edit, i, j, (edit, i, j) in selected, blocks, original


def means(rows):
    return tuple(average(x) for x in zip(*rows, strict=True))


def report(values):
    def pp(x):
        return f"{float(10000 * x):.8f}"

    result = {k: pp(x) for k, x in zip(FORECAST, values, strict=True)}
    result["paired_minus_independent"] = pp(values[2] - values[1])
    return result


def run(write=False):
    all_scores = defaultdict(lambda: defaultdict(list))
    individual = []
    for edit, i, j, chosen, blocks, original in inputs():
        for n, z in [(0, original), *integrate(blocks)]:
            all_scores[0, n][edit].append(z)
            if chosen:
                all_scores[1, n][edit].append(z)
                individual.append(
                    dict(edit=edit, left=i, right=j, blocks=n, **report(z))
                )
    table = []
    for (shown, n), scores in sorted(all_scores.items(), reverse=True):
        per_window = defaultdict(list)
        for edit, values in scores.items():
            per_window[edit[:3]].append(means(values))
        summaries = {w: means(g) for w, g in sorted(per_window.items())}

        def record(level, only, omit, estimate):
            keys = {w for w in summaries if (not only or w == only) and w != omit}
            edits = [e for e in scores if e[:3] in keys]
            row = dict(
                shown=shown,
                blocks=n,
                level=level,
                only=only,
                omit=omit,
                windows=len(keys),
                edits=len(edits),
                links=sum(len(scores[e]) for e in edits),
                **report(estimate),
            )
            table.append(row)
            if n in (0, 8) and not only and not omit:
                print(*row.values())

        record("links", "", "", means([z for g in scores.values() for z in g]))
        record("windows", "", "", means(summaries.values()))
        for w, v in summaries.items():
            record("windows", w, "", v)
            record("windows", "", w, means(z for k, z in summaries.items() if k != w))
    emit("split.csv", table, write, OUT)
    emit("split_links.csv.gz", individual, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
