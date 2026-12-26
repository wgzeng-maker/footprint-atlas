"""Summaries of double-edit checks. Every comparison uses the same double cases."""

from collections import Counter, defaultdict
from itertools import groupby
from math import fsum
from statistics import fmean


def records(doc):
    for w in doc["windows"]:
        for c in w["combinations"]:
            yield w["window"], c


def metrics(c):
    """Pilot ranks on integer counts. A positive score need not pass the check."""
    site, pair = c["rules"][:2]
    p, a, b = pair["tables"][0]
    return dict(
        shortfall=pair.get("change", [0])[0],
        site=site.get("change", [0])[0],
        movement=max(
            sum(abs(u - v) for u, v in zip(x, p, strict=True)) // 2 for x in (a, b)
        ),
        uniform=0,
    )


def weights(values):
    """Allocate a top-quarter budget fractionally at every tie."""
    if not values:
        raise ValueError("Cannot rank an empty panel")
    left = len(values) / 4
    out = [0.0] * len(values)
    order = sorted(range(len(values)), key=values.__getitem__, reverse=True)
    for _, indices in groupby(order, key=values.__getitem__):
        group = list(indices)
        take = min(left, len(group))
        for i in group:
            out[i] = take / len(group)
        left -= take
        if not left:
            break
    return out


def average(pairs, equal=False):
    if not equal:
        return fmean(v for w, v in pairs)
    groups = defaultdict(list)
    for w, v in pairs:
        groups[w].append(v)
    return fmean(fmean(g) for g in groups.values())


def rank(panel):
    pilots = [metrics(c) for w, c in panel]
    for measure in ("selected", "global_mean"):
        target = [c["check"][measure] for w, c in panel]
        result = {}
        for key in pilots[0]:
            weight = weights([v[key] for v in pilots])
            result[key] = fsum(
                r * f for r, f in zip(target, weight, strict=True)
            ) / sum(weight)
        for ref, v in result.items():
            yield dict(
                measure=measure, reference=ref, score=v, gain=result["shortfall"] - v
            )


def compare(panel):
    for measure, sign in (("loss", -1), ("bits", 1), ("all_loss", -1)):
        base = "mean" if measure == "all_loss" else "product"
        for ref in panel[0][1]["check"][measure]:
            scores = []
            gains = []
            for w, c in panel:
                m = c["check"][measure]
                scores.append((w, m[ref]))
                gains.append((w, sign * (m[base] - m[ref])))
            yield dict(
                measure=measure,
                reference=ref,
                score=average(scores),
                equal=average(scores, True),
                gain=average(gains),
                equal_gain=average(gains, True),
                wins=sum(v > 0 for w, v in gains),
                tied=sum(v == 0 for w, v in gains),
            )


def benchmarks(items, method):
    """Include the pooled estimate and every leave-one-window-out estimate."""
    windows = sorted({w for w, c in items})
    if not windows:
        return
    for removed in [""] + (windows if len(windows) > 1 else []):
        panel = [(w, c) for w, c in items if w != removed]
        for summary in method(panel):
            yield dict(
                omitted=removed,
                n=len(panel),
                windows=len(windows) - int(bool(removed)),
                **summary,
            )


def inventory(doc):
    counts = defaultdict(Counter)
    for w, c in records(doc):
        for r in c["rules"]:
            row = counts[r["family"]]
            row["searched"] += r["searched"]
            row["eligible"] += r["eligible"]
            row["combinations"] += 1
            row["available"] += int(r["eligible"] > 0)
            row["warnings"] += int(bool(r["event"]))
            row["positive"] += int(min(r.get("change", [0])) > 0)
            row["repeated"] += int(r["status"] in ("passed", "repeated"))
            row["passed"] += int(r["status"] == "passed")
    return counts
