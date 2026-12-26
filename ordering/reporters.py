"""Freeze opposing annotations on one sample and inspect the same rules on three others."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
import hashlib
from itertools import product
from pathlib import Path
import numpy as np

from activation.extract import OUT as PANEL, require
from activation.measures import DIGEST
from activation.tables import table
from footprint_atlas import dominance as order
from mixtures import partial, time_reads, matched

RESULTS = Path(__file__).resolve().with_name("results")
TIMES = (120, 480)
WIDTHS = (5, 6, 7, 8)
SAMPLES = (("main", 1), ("main", 2), ("control", 1), ("control", 2))
METHODS = ("gapped", "relaxed")
PAIRS = ((1, 2), (0, 1), (0, 2))
CUTOFF = Fraction(1, 160)
MIN = Fraction(1, 20)
GAIN = Fraction(1, 50)


def read_tf():
    require(
        hashlib.sha256(PANEL.read_bytes()).hexdigest() == DIGEST, "TF ledger changed"
    )
    records = {}
    with PANEL.open("rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            n, t = int(r["sites"]), int(r["minute"])
            if n not in WIDTHS or t not in TIMES:
                continue
            raw = list(map(int, r["patterns"].split("|")))
            require(
                len(raw) == 1 << n
                and min(raw) >= 0
                and sum(raw) == int(r["molecules"]),
                "Changed TF histogram",
            )
            key = n, t, int(r["background"]), r["series"], int(r["rep"])
            require(key not in records, "Duplicate TF table")
            records[key] = {i: y for i, y in enumerate(raw) if y}
    require(len(records) == 96, "Missing TF tables")
    return records


def hist(x, w, n, view="both"):
    """Compress edge states in ascending motif order, including forced bits."""
    code = matched.labels(x, view)
    width = 2 * n if view == "individual" else n
    require(code.shape == (len(w), width), "Unexpected number of probes")
    scale = 1 << np.arange(width - 1, -1, -1, dtype=np.int64)
    lo = (code == 1) @ scale
    hi = (code != 0) @ scale

    def aggregate(a, weights):
        return {i: int(k) for i, k in enumerate(np.bincount(a, weights=weights)) if k}

    keep = lo == hi
    return aggregate(lo, w), aggregate(hi, w), aggregate(lo[keep], w[keep])


def read_edges(view="both", backgrounds=(0, 1, 2)):
    original = {
        (r["run"], r["method"], r["background"], r["sites"]): r
        for r in time_reads.stored()
    }
    rows = {}
    for r in partial.stored():
        n, t = int(r["sites"]), int(r["minute"])
        if t not in TIMES or n not in WIDTHS or int(r["background"]) not in backgrounds:
            continue
        k = (n, t, int(r["background"]), r["series"], int(r["rep"]), r["method"])
        require(k not in rows and r["method"] in METHODS, "Mismatch in edge tables")
        x, w = partial.decode(
            r, original[(r["run"], r["method"], r["background"], r["sites"])]
        )
        rows[k] = hist(x, w, n, view)
        lo, hi, forced = rows[k]
        require(
            sum(lo.values()) == sum(hi.values()) == int(r["converted"])
            and 0 < sum(forced.values()) <= sum(lo.values()),
            "Lost converted reads",
        )
    require(len(rows) == 64 * len(backgrounds), "Missing edge tables")
    return rows


@lru_cache(None)
def bases(n):
    rules = list(order.simple(n))
    truth = np.array([[f(x) for x in range(1 << n)] for _, f in rules], dtype=np.int64)
    types = np.array([s for s, f in rules])
    return [(k, truth[types == k]) for k in ("site", "count", "pair", "triple")]


def baselines(f, n):
    require(f.denominator < 1 << 62, "Large integer table")
    data = np.array([f.weights.get(i, 0) for i in range(1 << n)], dtype=np.int64)
    scores = {
        k: Fraction(int((v @ data).max(initial=0)), f.denominator) for k, v in bases(n)
    }
    scores["simple"] = max(scores[k] for k in ("site", "count", "pair"))
    scores["three"] = max(scores["simple"], scores["triple"])
    return scores


def choose(x, n):
    rule, w = x.best()
    simple = baselines(x, n)
    require(w >= simple["three"], "A restricted label improved the global optimum")
    return rule, w


def summarize(key, tf, edges):
    (a, b), n, t = key

    def tables(s, r):
        return tf[n, t, a, s, r], tf[n, t, b, s, r]

    x = order.contrast(*tables(*SAMPLES[0]))
    train = dict(more=x, less=x.reverse())
    tag = dict(first=a, second=b, sites=n, minute=t)
    summary = []
    details = []
    chemistry = []
    for direction, model in train.items():
        rule, value = choose(model, n)
        sign = 1 if direction == "more" else -1
        who = dict(**tag, direction=direction)
        labels = rule.describe(range(1, n + 1))
        effects = []
        p = []
        lows = []
        highs = []
        gains = []
        higher = []
        chem = []
        for s, r in SAMPLES:
            held = (s, r) != SAMPLES[0]
            u, v = tables(s, r)
            left, right = sum(u.values()), sum(v.values())
            first_hit, second_hit = rule.count(u), rule.count(v)
            j = order.contrast(u, v) if sign == 1 else order.contrast(v, u)
            effect = j.effect(rule)
            require(
                effect
                == sign * (Fraction(second_hit, right) - Fraction(first_hit, left)),
                "Label mismatch",
            )
            base = baselines(j, n)
            low, high = model.extremes(j) if held else (value, value)
            require(low <= effect <= high, "Outside optimal-rule bounds")
            size = j.best()[1]
            require(size >= max(high, base["three"]), "Inconsistent envelope")
            effects.append(effect)
            fish = (
                (
                    order.upper_tail(first_hit, left, second_hit, right)
                    if sign == 1
                    else order.upper_tail(second_hit, right, first_hit, left)
                )
                if held
                else None
            )
            if held:
                p.append(fish)
                lows.append(low)
                highs.append(high)
                gains.append(effect - base["simple"])
                higher.append(effect - base["three"])
            fk = dict(**who, series=s, rep=r)
            details.append(
                dict(
                    **fk,
                    first_hit=first_hit,
                    first_n=left,
                    second_hit=second_hit,
                    second_n=right,
                    effect=float(effect),
                    min_tied=float(low),
                    max_tied=float(high),
                    refit=float(size),
                    **{k: float(v) for k, v in base.items()},
                    gain=float(effect - base["simple"]),
                    p=None if fish is None else format(float(fish), ".12g"),
                )
            )
            for method in METHODS:
                gu, gv = [edges[n, t, bg, s, r, method] for bg in (a, b)]
                worst, best = order.bounds(gu, gv, sign)
                ltr, utr = worst.effect(rule), best.effect(rule)
                cc = sign * order.contrast(gu[2], gv[2]).effect(rule)
                require(ltr <= utr, "Missing-call range inverted")
                chemistry.append(
                    dict(
                        **fk,
                        method=method,
                        first_total=sum(gu[0].values()),
                        first_complete=sum(gu[2].values()),
                        second_total=sum(gv[0].values()),
                        second_complete=sum(gv[2].values()),
                        complete_effect=float(cc),
                        low=float(ltr),
                        high=float(utr),
                    )
                )
                if held:
                    chem.append((ltr, cc, utr))
        supported = min(effects) >= MIN and max(p) <= CUTOFF
        summary.append(
            dict(
                **who,
                words="|".join(str(v) for v in rule.clauses),
                label=labels,
                clauses=len(rule.clauses),
                largest=max((w.bit_count() for w in rule.clauses), default=0),
                discovery=float(value),
                held_min=float(min(effects[1:])),
                held_max=float(max(effects[1:])),
                max_p=format(float(max(p)), ".12g"),
                passed=int(supported),
                min_gain=float(min(gains)),
                gain_ok=int(min(gains) >= GAIN),
                three_gain=float(min(higher)),
                tie_floor=float(min(lows)),
                tie_span=float(max(v - u for u, v in zip(lows, highs, strict=True))),
                tie_ok=int(min(lows) > 0),
                mark_min=float(min(v[0] for v in chem)),
                mark_complete=float(min(v[1] for v in chem)),
                mark_ok=int(min(v[0] for v in chem) > 0),
            )
        )
    return summary, details, chemistry


def run():
    a, b = read_tf(), read_edges()
    rules = []
    details = []
    edges = []
    final = []
    for k in product(PAIRS, WIDTHS, TIMES):
        info, test, chemical = summarize(k, a, b)
        rules.extend(info)
        details.extend(test)
        edges.extend(chemical)
        good = {
            key: int(all(q[key] for q in info))
            for key in ("passed", "gain_ok", "tie_ok", "mark_ok")
        }
        final.append(
            dict(
                **{key: info[0][key] for key in ("first", "second", "sites", "minute")},
                **good,
                robust=int(all(good[q] for q in ("passed", "tie_ok", "mark_ok"))),
            )
        )
    return dict(rules=rules, checks=details, edges=edges, decisions=final)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    tables = run()
    for k, v in tables.items():
        table(k, v, args.write, RESULTS)
    for a, b in PAIRS:
        q = [r for r in tables["decisions"] if r["first"] == a and r["second"] == b]
        print(
            a,
            b,
            "of",
            len(q),
            dict(
                Counter(
                    key
                    for r in q
                    for key in ("passed", "gain_ok", "tie_ok", "mark_ok", "robust")
                    if r[key]
                )
            ),
        )


if __name__ == "__main__":
    main()
