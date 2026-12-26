"""Check four-probe fits from individual ternary bins and box-constrained optimality."""

from collections import Counter, defaultdict
from itertools import product
from statistics import mean
from check_order import ROOT, OUT, read, need, tables, keys, edge_histogram, close

POSSIBLE = list(product(range(3), repeat=4))
MODELS = ("full", "inner", "outer", "constant", "product")
RATE_KEYS = (*MODELS, "broken", "edges", "one_open", "two_open", "copy")


def record(r):
    n, t, b, s, rep = keys(r)
    return r["method"], r["layout"], n, t, int(r["motif"]), s, rep, b


def value(a, b, c, d):
    return (b * 2 + c) * 4 + 2 * a + d


def fixed(name):
    return [
        int(
            j // 4 == 3
            and (name == "edges" or j % 4 == 0 or (name == "one_open" and j % 4 != 3))
        )
        for j in range(16)
    ]


def features(hist):
    idx = Counter()
    for w, cnt in zip(POSSIBLE, hist, strict=True):
        if 2 not in w:
            idx[value(*w)] = cnt
    n = sum(idx.values())
    full = [idx[i] / n for i in range(16)]
    inner = [sum(full[4 * i : 4 * i + 4]) for i in range(4)]
    outer = [sum(full[i::4]) for i in range(4)]
    return dict(
        full=full,
        inner=inner,
        outer=outer,
        constant=[1.0],
        product=[a * b for a, b in product(inner, outer)],
    ), n


def retrieve():
    raw = edge_histogram()
    tf = tables()
    data = {}
    target = {}
    for r in read(ROOT / "ordering" / "four.csv.gz"):
        hist = list(map(int, r["cells"].split("|")))
        grid = record(r)
        m, v, n, t, j, s, rep, b = grid
        k = keys(r)
        y = tf[k]
        hit = sum(x for i, x in enumerate(y) if format(i, f"0{n}b")[j - 1] == "1")
        target[grid] = hit / sum(y)
        edge = Counter()
        for word, h in raw[*k, m].items():
            edge[word[2 * j - 2 : 2 * j]] += h
        reduced = Counter()
        for w, h in zip(POSSIBLE, hist, strict=True):
            reduced[w[1:3]] += h
        need(edge == reduced and grid not in data)
        data[grid] = (*features(hist), hist)
    need(len(data) == 2080)
    return data, target


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def optimal(data, target):
    out = {}
    for row in read(OUT / "flank_models.csv"):
        m, v, n, name, penalty = (
            row["method"],
            row["layout"],
            int(row["omitted"]),
            row["model"],
            float(row["penalty"]),
        )
        coeff = list(map(float, row["weights"].split("|")))
        need(min(coeff) >= 0 and max(coeff) <= 1)
        values = []
        for k in data:
            method, layout, width, _, _, series, rep, b = k
            if (
                method == m
                and layout == v
                and width != n
                and (series, rep) == ("main", 1)
                and b in (1, 2)
            ):
                values.append((data[k][0][name], target[k]))
        need(len(values) == int(row["train"]))
        center = mean(y for x, y in values)
        grad = [penalty * (c - center) for c in coeff]
        for x, y in values:
            err = dot(x, coeff) - y
            for i, z in enumerate(x):
                grad[i] += err * z
        # First-order conditions are sufficient since the positive ridge term gives a strictly convex objective.
        for g, c in zip(grad, coeff, strict=True):
            need(abs(g) < 1e-7 or (c == 0 and g > 0) or (c == 1 and g < 0))
        out[m, v, n, penalty, name] = coeff
    need(len(out) == 240)
    return out


def score(data, target, params):
    completions = [
        [value(*w) for w in product(*[(0, 1) if k == 2 else (k,) for k in pattern])]
        for pattern in POSSIBLE
    ]
    seen = {}
    for row in read(OUT / "flank_rates.csv"):
        k = record(row)
        m, v, n, t, j, s, rep, b = k
        x, complete, hist = data[k]
        need(int(row["n_complete"]) == complete and int(row["n_raw"]) == sum(hist))
        close(target[k], row["tf"])
        close(target[m, v, n, t, j, "main", 1, b], row["copy"])
        for model in MODELS:
            close(dot(params[m, v, n, 0.1, model], x[model]), row[model])
        close(dot(params[m, v, n, 0.1, "full"], x["product"]), row["broken"])
        for key in ("edges", "one_open", "two_open", "inner", "outer", "full"):
            if key in MODELS:
                p = params[m, v, n, 0.1, key]
                if key == "inner":
                    p = [p[i // 4] for i in range(16)]
                if key == "outer":
                    p = [p[i % 4] for i in range(16)]
            else:
                p = fixed(key)
            close(dot(p, x["full"]), row[key])
            for side, fn in (("low", min), ("high", max)):
                rate = sum(
                    c * fn(p[i] for i in possible)
                    for c, possible in zip(hist, completions, strict=True)
                    if c
                ) / sum(hist)
                close(rate, row[key + "_" + side])
        need(k not in seen and (s, rep) != ("main", 1))
        seen[k] = row
    need(len(seen) == 1560)
    return seen


def scores(held):
    averages = defaultdict(list)
    for r in read(OUT / "flank_designs.csv"):
        m, v, n, t, s, rep, metric = (
            r["method"],
            r["layout"],
            int(r["sites"]),
            int(r["minute"]),
            r["series"],
            int(r["rep"]),
            r["metric"],
        )
        for name in RATE_KEYS:
            errors = []
            for j in range(1, n + 1):

                def score(b):
                    obs = held[m, v, n, t, j, s, rep, b]
                    return float(obs[name]) - float(obs["tf"])

                if metric == "levels":
                    errors.extend((abs(score(1)), abs(score(2))))
                elif metric == "spaced":
                    errors.append(abs(score(0)))
                elif metric == "difference" or j == 1:
                    errors.append(abs(score(1) - score(2)))
            need(len(errors) == int(r["cases"]))
            close(mean(errors), r[name])
            averages[m, v, s, rep, metric, name].append(mean(errors))
    for r in read(OUT / "flank_scores.csv"):
        if float(r["penalty"]) != 0.1:
            continue
        for name in RATE_KEYS:
            a = averages.pop(
                (
                    r["method"],
                    r["layout"],
                    r["series"],
                    int(r["rep"]),
                    r["metric"],
                    name,
                )
            )
            need(len(a) == 8)
            close(mean(a), r[name])
    need(not averages)


if __name__ == "__main__":
    data, target = retrieve()
    scores(score(data, target, optimal(data, target)))
    print(
        "Checked all 2,080 four-probe tables, 240 optimal fits, 1,560 later scores and the primary comparisons."
    )
