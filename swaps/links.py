"""Test for changes in association after preserving both observed site frequencies."""

import argparse
from decimal import Decimal, localcontext
from itertools import product
from statistics import fmean
from footprint_atlas import odds_change as test
from patches.tables import emit, require
from . import audit

FAMILY = 162
PRIMARY = (("main", "480"), ("control", "480"))
CHECKS = (
    ("main", "1440"),
    ("control", "1440"),
    ("dose", "1000"),
    ("pilot", "1440"),
    ("main", "0"),
    ("pilot", "0"),
    ("rtetr", "1440"),
    ("label", "3.25"),
    ("label", "15"),
    ("label", "30"),
)
ALL = tuple(product(("1", "2"), range(1, 10), range(1, 10)))


def probability(q):
    # Keep extreme tails readable without rounding them to zero. Decisions
    # themselves always use integer comparisons on exact fractions.
    with localcontext() as ctx:
        ctx.prec = 13
        return f"{Decimal(q.numerator) / Decimal(q.denominator):.9e}"


def fmt(x):
    return f"{x:.9f}"


def design(item):
    bg, slot, target = item
    pos = 274 + 37 * (target - 1)
    return dict(
        background=bg,
        slot=slot,
        target=target,
        left=pos,
        right=pos + 21,
        distance=37 * abs(target - slot),
        role="changed"
        if slot == target
        else "intact"
        if target < slot
        else "scrambled",
    )


def changes(x, y):
    p, q, z, original = audit.fraction(x)
    a, b, w, alt = audit.fraction(y)
    return dict(
        left_shift=a - p,
        right_shift=b - q,
        both=w - z,
        within=w / a - z / p,
        reverse=w / b - z / q,
        log_odds=alt - original,
    )


def samples(tables, item, groups, view):
    bg, slot, target = item
    for (s, t), r in product(groups, ("1", "2")):
        key = s, t, r, view, bg
        x, y = (tables[(*key, str(n), str(target))] for n in (slot - 1, slot))
        yield dict(series=s, level=t, rep=r, view=view, **design(item)), x, y


def evaluate(tables, item, groups, view, *, complete=False):
    collected = []
    tests = []
    for z, x, y in samples(tables, item, groups, view):
        a, b = audit.ledger(x), audit.ledger(y)
        score = (test.observed if complete else test.worst)(a, b)
        tests.append(score)
        collected.append(
            dict(
                **z,
                na=sum(a),
                nb=sum(b),
                known_a=sum(a[:4]),
                known_b=sum(b[:4]),
                **changes(x, y),
                down=probability(score.decrease),
                up=probability(score.increase),
                sign=score.sign,
                passes=score.passes(FAMILY),
            )
        )
    return test.conjunction(tests), collected


def summary(rows, sign):
    quiet = max(abs(r[name]) for r in rows for name in ("left_shift", "right_shift"))
    return dict(
        quiet=quiet <= 0.05 + 1e-12,
        largest_site=fmt(quiet),
        **{
            name: fmt(fmean(r[name] for r in rows))
            for name in (
                "left_shift",
                "right_shift",
                "both",
                "within",
                "reverse",
                "log_odds",
            )
        },
        weakest=fmt(min(sign * r["log_odds"] for r in rows)),
        smallest_readable=min(min(r["known_a"], r["known_b"]) for r in rows),
    )


def direction(score):
    return score.sign if score.passes(FAMILY) else 0


def primary(tables):
    for item in ALL:
        links = []
        scores = {}
        for view in audit.VIEWS:
            group, rows = evaluate(tables, item, PRIMARY, view)
            links += rows
            scores[view] = group
        raw, first = scores["gapped"], links[:4]
        exact, _ = evaluate(tables, item, PRIMARY, "gapped", complete=True)
        passed = direction(raw) != 0 and direction(raw) == direction(scores["relaxed"])
        collapsed = links[-4:]
        headline = dict(
            **design(item),
            called_only=direction(exact),
            **{name: direction(score) for name, score in scores.items()},
            pass_both=passed,
            collapse_direction=passed
            and all(z["log_odds"] * raw.sign > 0 for z in collapsed),
            decrease=probability(raw.decrease),
            increase=probability(raw.increase),
            adjusted=probability(raw.adjusted(FAMILY)),
            **summary(first, raw.sign),
        )
        yield headline, links


def checks(tables, winners):
    for row in winners:
        item = tuple(row[k] for k in ("background", "slot", "target"))
        sign = row["gapped"]
        for sample in CHECKS:
            main, results = evaluate(tables, item, (sample,), "gapped")
            other, _ = evaluate(tables, item, (sample,), "relaxed")
            yield dict(
                **design(item),
                series=sample[0],
                level=sample[1],
                expected=sign,
                gapped=direction(main),
                relaxed=direction(other),
                kept=direction(main) == direction(other) == sign,
                both_signs=all(r["log_odds"] * sign > 0 for r in results),
                adjusted=probability(main.adjusted(FAMILY)),
                **summary(results, sign),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--primary-only", action="store_true")
    args = p.parse_args()
    panel = audit.local()
    rows, details = zip(*primary(panel), strict=True)
    require(len(rows) == FAMILY, "Missing target")
    emit("edges.csv", rows, args.write, audit.OUT)
    emit(
        "edge_checks.csv.gz",
        (
            {k: fmt(v) if isinstance(v, float) else v for k, v in z.items()}
            for r in details
            for z in r
        ),
        args.write,
        audit.OUT,
    )
    winners = [r for r in rows if r["pass_both"]]
    print(
        "Both mappings",
        len(winners),
        "at unchanged blocks",
        sum(r["role"] != "changed" for r in winners),
        flush=True,
    )
    if not args.primary_only and winners:
        emit("edge_controls.csv", checks(panel, winners), args.write, audit.OUT)


if __name__ == "__main__":
    main()
