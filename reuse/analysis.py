"""Evaluate measured co-marking forecasts at the later observed margins."""

import argparse
from itertools import pairwise, product

import numpy as np

from footprint_atlas.mark_links import overlap
from mixtures.time_source import LEVELS
from patches.tables import emit
from . import panel


def index():
    for s, times in LEVELS.items():
        for early, late in pairwise(times):
            for rep, method, (target, other), n, kind in product(
                panel.REPS, panel.MAPPINGS, panel.VERSIONS, panel.COUNTS, panel.KINDS
            ):
                yield dict(
                    series=s,
                    early=early,
                    late=late,
                    rep=rep,
                    method=method,
                    target=target,
                    peer=other,
                    sites=n,
                    kind=kind,
                )


def sample(data, case, when, which="target", partner=True):
    rep = case["rep"]
    return data[
        (
            case["series"],
            case[when],
            3 - rep if partner else rep,
            case["method"],
            case[which],
            case["sites"],
            case["kind"],
        )
    ]


def forecasts(data, case, cross=True):
    """Never take a target later association as input. The target margins are supplied separately."""
    first = sample(data, case, "early", partner=cross).theta
    last = sample(data, case, "late", "peer", cross).theta
    ref = sample(data, case, "early", "peer", cross).theta
    methods = {
        "independent": 0.0,
        "common": first.mean(),
        "early": first,
        "peer": last,
        "mean": (first + last) / 2,
        "change": first + last - ref,
    }
    if cross:
        methods["repeat"] = sample(data, case, "late").theta
    return methods


def evaluate(data, case):
    target = sample(data, case, "late", partner=False)
    for cross in (True, False):
        methods = forecasts(data, case, cross)
        # One extra row of predictions per candidate early link. The
        # resulting average is exact over uniform random reassignments.
        array = np.stack([np.broadcast_to(t, target.x.shape) for t in methods.values()])
        shuffled = np.broadcast_to(
            methods["early"][:, None], (len(target.n), len(target.n))
        )
        z = overlap(target.x, target.y, np.vstack((array, shuffled)))
        error = 100 * (z - target.joint)
        # On edge-unmarked rows, P(promoter marked) = (y-z)/(1-x).
        for i, method in enumerate((*methods, "shuffle")):
            diff = error[i] if method != "shuffle" else error[i:]
            yield dict(
                **case,
                source="other" if cross else "same",
                model=method,
                mse=float(np.mean(diff**2)),
                mae=float(abs(diff).mean()),
                within=float(np.mean((diff / (1 - target.x)) ** 2)),
            )


def shift(data, case):
    """Evaluate independent-label alignment and worst-case changes."""
    a = sample(data, case, "early", partner=False)
    b = sample(data, case, "late", partner=False)
    own = b.theta - a.theta
    low, high = b.low - a.high, b.high - a.low
    earlier = sample(data, case, "early")
    late = sample(data, case, "late")
    other_early = sample(data, case, "early", "peer")
    other_late = sample(data, case, "late", "peer")
    out = dict(
        **case,
        links=len(b.n),
        early_total=int(a.table[0].sum()),
        late_total=int(b.table[0].sum()),
        early_min=int(a.n.min()),
        late_min=int(b.n.min()),
        t1=float(a.theta.mean()),
        t2=float(b.theta.mean()),
        delta=float(own.mean()),
        low=float(low.mean()),
        high=float(high.mean()),
        certain_up=int((low > 0).sum()),
        certain_down=int((high < 0).sum()),
        observed_up=int((own > 0).sum()),
        observed_down=int((own < 0).sum()),
        gap=float(100 * ((b.y - b.joint) / (1 - b.x) - b.y).mean()),
        delta_joint=float(100 * (b.joint - a.joint).mean()),
        delta_within=float(
            100 * ((b.y - b.joint) / (1 - b.x) - (a.y - a.joint) / (1 - a.x)).mean()
        ),
    )
    for tag, start, end in (("same", earlier, late), ("peer", other_early, other_late)):
        d = end.theta - start.theta
        matched = own * d
        out[tag + "_product"] = float(matched.mean())
        out[tag + "_centered"] = float(((own - own.mean()) * (d - d.mean())).mean())
        out[tag + "_agree"] = int((matched > 0).sum())
    return out


def links(data):
    for (s, t, r, m, b, k, kind), g in sorted(data.items()):
        offsets = panel.probes(b, k)
        for (i, j), table in zip(panel.layout(k, kind), g.table, strict=True):
            yield dict(
                series=s,
                minute=t,
                rep=r,
                method=m,
                background=b,
                sites=k,
                kind=kind,
                first=offsets[i],
                second=offsets[j],
                **{
                    "n" + p + q: int(table[v, u])
                    for v, p in enumerate("MUx")
                    for u, q in enumerate("MUx")
                },
            )


def pretty(record):
    return {k: f"{v:.9f}" if isinstance(v, float) else v for k, v in record.items()}


def output(name, records, write):
    emit(name, map(pretty, records), write, panel.OUT)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = panel.load()
    output("links.csv.gz", links(data), args.write)
    output("shifts.csv.gz", (shift(data, case) for case in index()), args.write)
    for series in LEVELS:
        output(
            series + ".csv.gz",
            (
                row
                for case in index()
                if case["series"] == series
                for row in evaluate(data, case)
            ),
            args.write,
        )


if __name__ == "__main__":
    main()
