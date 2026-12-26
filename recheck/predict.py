"""Separate the question of logical necessity from prediction error."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import combinations, product
from math import log, sqrt, fsum
from statistics import fmean
from footprint_atlas.pair_evidence import ranges
from patches.tables import data, emit, require
from reuse.audit import estimate
from . import audit

MODELS = (
    "zero",
    "pilot",
    "independent",
    "fixed",
    "matched",
    "half",
    "wt_fixed",
    "wt_edit",
    "wt_update",
)
CONTROLS = ("independent", "distance", "predicted")
VIEWS = ("all", "R", "W")
SPLIT = ("pilot", "second", "third")


def fmt(t):
    return "" if t is None else f"{float(t):.10f}"


def bits(matrix, i, j, which=None):
    if which is not None:
        (u, a), (v, b) = audit.columns(matrix, (i, j), which)
        n = audit.BLOCKS[which][1]
    else:
        u, v = matrix[i], matrix[j]
        n = 192
        a, b = u.bit_count(), v.bit_count()
    d = (u & v).bit_count()
    return (n - a - b + d, b - d, a - d, d)


def theta(h):
    a, b, c, d = h[:4]
    return log((2 * a + 1) * (2 * d + 1) / ((2 * b + 1) * (2 * c + 1)))


def conditional(h, strength=None):
    _, b, c, d = h[:4]
    if not c + d:
        return None
    if strength is None:
        return d / (c + d)
    n = sum(h[:4])
    return estimate((c + d) / n, (b + d) / n, strength) * n / (c + d)


def forecasts(X, Y, a, b):
    # X,Y come from the pilot. Later *edited* rows enter only by the two
    # margins and total. The returned model values do not access their overlap.
    w, z = theta(X), theta(Y)

    def diff(t, u):
        return conditional(b, u) - conditional(a, t)

    orig = theta(a)
    return dict(
        zero=0.0,
        pilot=conditional(Y) - conditional(X),
        independent=diff(0.0, 0.0),
        fixed=diff(w, w),
        matched=diff(w, z),
        half=diff(w, (w + z) / 2),
        wt_fixed=conditional(b, orig) - conditional(a),
        wt_edit=conditional(b, z) - conditional(a),
        wt_update=conditional(b, orig + z - w) - conditional(a),
    )


def selections():
    return [
        r
        for r in data(audit.OUT / "edits.csv.gz")
        if r["edits"] == "1" and r["selection"] == "pilot" and r["metric"] == "within"
    ]


def selected(rows, draws):
    for r in rows:
        if r["outcome"] == "none":
            continue
        v = draws[r["window"]]
        m = int(r["minimum"])
        key = r["edit"].split("-", 1)[1]
        i, j = int(r["left"]), int(r["right"])

        def cells(label):
            return tuple(bits(v[k], i, j, label) for k in ("WT", key))

        X, Y = cells("pilot")
        for k in SPLIT[1:]:
            a, b = cells(k)
            minimum = min(sum(a[2:]), sum(b[2:]))
            require(minimum == int(r[k + "_n"]), "Mismatched support")
            if minimum < m:
                continue
            target = conditional(b) - conditional(a)
            p = forecasts(X, Y, a, b)
            require(
                abs(target - float(r[k + "_delta"])) < 5.01e-11
                and abs(p["pilot"] - float(r["pilot_delta"])) < 5.01e-11,
                "Conditional mismatch",
            )
            yield dict(
                window=r["window"],
                edit=r["edit"],
                left=i,
                right=j,
                minimum=m,
                block=k,
                n=minimum,
                wt="|".join(map(str, a)),
                alt="|".join(map(str, b)),
                target=target,
                **p,
            )


def bin_id(i, j):
    return bisect_left((15, 30, 60, 120, 240, 480), j - i)


def distance(draws):
    by_window = defaultdict(list)
    for w, versions in draws.items():
        z = versions["WT"]
        for i, j in combinations(sorted(z), 2):
            by_window[w, bin_id(i, j)].append(theta(bits(z, i, j)))
    sums = {k: (fsum(v), len(v)) for k, v in by_window.items()}
    target = defaultdict(list)
    for (_, d), (t, n) in sums.items():
        target[d].append((t, n))
    return {
        (w, d): (fsum(t for t, n in target[d]) - v) / (sum(n for t, n in target[d]) - m)
        for (w, d), (v, m) in sums.items()
        if sum(n for t, n in target[d]) > m
    }


def measured(rows, draws):
    pooled = distance(draws)
    refs = {}
    for r in data(audit.OUT.parent.parent / "footprint_atlas" / "mouse.csv.gz"):
        w = r["window"]
        pos = list(map(int, r["sites"].split("|")))
        buf = bytes.fromhex(r["calls"])
        require(
            len(buf) == int(r["rows"]) * len(pos)
            and max(buf) <= 2
            and pos == list(draws[w]["WT"]),
            "Measured input",
        )
        refs[w] = {p: buf[j :: len(pos)] for j, p in enumerate(pos)}
    # Evaluate one record per unique selected pair and window.
    grouped = defaultdict(list)
    for r in rows:
        if r["minimum"] == "5" and r["outcome"] != "none":
            grouped[r["window"], int(r["left"]), int(r["right"])].append(r)
    order = ((1, 1), (1, 2), (2, 1), (2, 2), (1, 0), (2, 0), (0, 1), (0, 2), (0, 0))
    for (w, i, j), group in sorted(grouped.items()):
        obs = Counter(zip(refs[w][i], refs[w][j], strict=True))
        h = tuple(obs[k] for k in order)
        pair = bits(draws[w]["WT"], i, j)
        size = sum(h[2:4])
        interval = ranges(h)[1][1]
        yield dict(
            window=w,
            left=i,
            right=j,
            selections=len(group),
            linked=sum(r["outcome"] == "linked" for r in group),
            cells="|".join(map(str, h)),
            rows=sum(h),
            both=sum(h[:4]),
            n=size,
            low=interval[0] if interval else None,
            high=interval[1] if interval else None,
            target=conditional(h),
            independent=conditional(h, 0),
            distance=conditional(h, pooled[w, bin_id(i, j)]),
            predicted=conditional(h, theta(pair)),
            simulated=conditional(pair),
        )


def parts(cases, which):
    # Score both check blocks when both meet the group size condition.
    if which == "measured":
        return cases
    n = Counter(r["edit"] for r in cases)
    return [r for r in cases if n[r["edit"]] == 2]


def score(rows, models, units, source):
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["window"]].append(r)
    require(len(grouped) > 1, "Too few windows for omission check")

    def reference(k):
        if source == "measured":
            return "distance"
        return "wt_fixed" if k.startswith("wt_") else "fixed"

    for model in models:
        values = []
        numbers = []
        for w, z in grouped.items():
            errors = [100 * (r[model] - r["target"]) for r in z]
            ref = [100 * (r[reference(model)] - r["target"]) for r in z]
            unit = 1 if units == "windows" else len(z)
            values.append(
                (
                    unit,
                    fmean(map(abs, errors)),
                    fmean(a * a for a in errors),
                    fmean(abs(b) - abs(a) for a, b in zip(errors, ref, strict=True)),
                    fmean(b * b - a * a for a, b in zip(errors, ref, strict=True)),
                )
            )
            if source != "measured":
                numbers.append(
                    (
                        unit,
                        fmean(float(r[model] * r["target"] > 0) for r in z),
                        fmean(
                            float(
                                r[model] * r["target"] > 0
                                and min(abs(r[model]), abs(r["target"])) + 1e-12 >= 0.1
                            )
                            for r in z
                        ),
                    )
                )
        total = sum(v[0] for v in values)

        def avg(which, data=values):
            return fsum(r[which] * r[0] for r in data) / total

        def omit(k):
            return min((avg(k) * total - r[k] * r[0]) / (total - r[0]) for r in values)

        yield dict(
            units=units,
            source=source,
            model=model,
            reference=reference(model),
            cases=len(rows),
            windows=len(grouped),
            mae=fmt(avg(1)),
            rmse=fmt(sqrt(avg(2))),
            mae_gain=fmt(avg(3)),
            mse_gain=fmt(avg(4)),
            least_mae_gain=fmt(omit(3)),
            least_mse_gain=fmt(omit(4)),
            same_sign=fmt(avg(1, numbers)) if numbers else "",
            same_large=fmt(avg(2, numbers)) if numbers else "",
        )


def evaluate(rows, original):
    for which, m, part, unit in product(
        ("edits", "measured"), audit.MINIMUM, VIEWS, ("edits", "windows")
    ):
        candidates = (
            r
            for r in (original if which == "measured" else rows)
            if (part == "all" or r["window"][0] == part)
            and (r["n"] >= m if which == "measured" else r["minimum"] == m)
        )
        z = parts(list(candidates), which)
        label = "pairs" if which == "measured" and unit == "edits" else unit
        for result in score(
            z, CONTROLS if which == "measured" else MODELS, label, which
        ):
            yield dict(panel=part, minimum=m, **result)


def packed(rows):
    for r in rows:
        yield {k: (v if isinstance(v, (int, str)) else fmt(v)) for k, v in r.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    z = selections()
    draws = audit.decode()
    rows = list(selected(z, draws))
    original = list(measured(z, draws))
    for file, items in [
        ("checks.csv.gz", packed(rows)),
        ("reference.csv", packed(original)),
        ("prediction.csv", evaluate(rows, original)),
    ]:
        emit(file, items, args.write, audit.OUT)


if __name__ == "__main__":
    main()
