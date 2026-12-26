"""Use only the additional archived draws available for a selected mouse panel."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import sqrt
from statistics import fmean

from hidden.terminal import histogram, extra_columns
from patches.tables import data, emit, require
from . import audit, predict

EXTRA = audit.OUT.parent.parent / "hidden" / "extra.csv.gz"
DIGEST = "8e7fac1cb890e44461365695537a91285b2f839597e99d70f7b4b9ab2c101c5f"
TRAIN = {"first64": "pilot", "next128": "pooled", "all192": None}


def load(draws):
    require(
        sha256(EXTRA.read_bytes()).hexdigest() == DIGEST, "Extra draws have changed"
    )
    tables = {}
    for r in data(EXTRA):
        w, k = r["window"], r["version"]
        require(
            w.startswith("R") and k in draws[w] and (w, k) not in tables,
            "Unexpected version",
        )
        positions = tuple(draws[w]["WT"])
        n = int(r["n"])
        require(
            len(bytes.fromhex(r["calls"])) == (n * len(positions) + 7) // 8,
            "Wrong width",
        )
        tables[w, k] = n, extra_columns(r, positions)
    counts = Counter(k == "WT" for w, k in tables)
    require(counts == {True: 9, False: 102}, "Unexpected extra draw counts")
    return tables


def limits(h):
    _, b, c, d = h
    n = sum(h)
    m = c + d
    if m == 0:
        return 0, None, None, None
    return m, F(d, m), F(max(0, m + b + d - n), m), F(min(m, b + d), m)


def category(r):
    if r["outcome"] == "none":
        return "none"
    if r["outcome"] != "linked":
        return "other"
    return "edited" if r["second_stage"] == r["third_stage"] == "3" else "linked"


def check(r, draws, extra, source):
    w, k = r["edit"].split("-", 1)
    if (w, k) not in extra:
        return None
    n = extra[w, k][0]
    if source == "320":
        if n < 320:
            return None
        n = 320
    require(n <= extra[w, "WT"][0], "Insufficient matched original draws")
    m = int(r["minimum"])
    i, j = int(r["left"]), int(r["right"])
    a, b = (histogram(extra[w, x][1], i, j, 0, n) for x in ("WT", k))
    u, v = limits(a), limits(b)
    group = min(u[0], v[0])
    stage = audit.evaluate(u, v, m)
    change = v[1] - u[1] if group else None
    direction = bool(stage and change * F(r["pilot_delta"]) > 0)
    hit = direction and stage != "0"
    preds = {}
    if stage:
        for lab, block in TRAIN.items():
            X, Y = (predict.bits(draws[w][x], i, j, block) for x in ("WT", k))
            model = predict.forecasts(X, Y, a, b)
            for name in ("fixed", "matched"):
                preds[lab + "_" + name] = model[name]
            preds["independent"] = model["independent"]
    return dict(
        source=source,
        minimum=m,
        edit=r["edit"],
        category=category(r),
        left=i,
        right=j,
        draws=n,
        wt="|".join(map(str, a)),
        alt="|".join(map(str, b)),
        n=group,
        stage=stage,
        keep=audit.retain(u, v, m),
        target=change,
        direction=int(direction),
        reached=int(hit),
        linked=int(hit and stage in ("2", "3")),
        edited=int(hit and stage == "3"),
        **preds,
    )


def run():
    panels = audit.decode()
    tables = load(panels)
    for r, source in product(predict.selections(), ("all", "320")):
        if category(r) != "none":
            row = check(r, panels, tables, source)
            if row is not None:
                yield row


def summary(chosen, rows):
    for m, source, subset in product(
        audit.MINIMUM, ("all", "320"), ("selected", "linked", "edited", "other")
    ):
        categories = {
            "selected": {"linked", "edited", "other"},
            "linked": {"linked", "edited"},
            "edited": {"edited"},
            "other": {"other"},
        }[subset]
        total = sum(
            int(r["minimum"]) == m and category(r) in categories for r in chosen
        )
        h = [
            r
            for r in rows
            if r["source"] == source
            and r["minimum"] == m
            and r["category"] in categories
        ]
        supported = [r for r in h if r["stage"]]
        yield dict(
            source=source,
            minimum=m,
            subset=subset,
            total=total,
            unavailable=total - len(h),
            available=len(h),
            few=len(h) - len(supported),
            supported=len(supported),
            windows=len({r["edit"].split("-")[0] for r in supported}),
            **{
                k: sum(r[k] for r in supported)
                for k in ("direction", "reached", "linked", "edited")
            },
        )
        if not supported:
            continue
        for model in ["independent"] + [
            k + "_" + v for k in TRAIN for v in ("fixed", "matched")
        ]:
            errors = [r[model] - float(r["target"]) for r in supported]
            by = {
                w: [
                    e
                    for r, e in zip(supported, errors, strict=True)
                    if r["edit"].startswith(w + "-")
                ]
                for w in {r["edit"].split("-")[0] for r in supported}
            }
            yield dict(
                source=source,
                minimum=m,
                subset=subset,
                model=model,
                cases=len(errors),
                windows=len(by),
                mae=fmean(map(abs, errors)),
                rmse=sqrt(fmean(e * e for e in errors)),
                by_window=fmean(fmean(map(abs, g)) for g in by.values()),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = list(run())
    cols = max(rows, key=len)
    rows = [{k: r.get(k, "") for k in cols} for r in rows]
    stats = list(summary(predict.selections(), rows))
    for name, items in [
        ("extra_edits.csv.gz", rows),
        ("extra.csv", [r for r in stats if "model" not in r]),
        ("extra_scores.csv", [r for r in stats if "model" in r]),
    ]:
        emit(name, predict.packed(items), args.write, audit.OUT)


if __name__ == "__main__":
    main()
