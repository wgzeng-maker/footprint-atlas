"""Bound matched contrasts with one fixed label per incomplete molecule."""

import argparse
import csv
from itertools import product
from math import log
from activation.extract import require
from activation.tables import table
from exposure import panel_reads
from footprint_atlas import matching, completions
from . import matched as m, time_source
from .select import RESULTS


def panels():
    keys = ("series", "design", "rep", "method", "early", "late", "view")
    with (RESULTS / "matched.csv").open(encoding="ascii", newline="") as f:
        saved = {tuple(r[k] for k in keys): r for r in csv.DictReader(f)}
    for view in m.VIEWS:
        data = m.projected(view)
        for s, times in time_source.LEVELS.items():
            for b, k, rep, rule in product(
                range(3), range(5, 9), (1, 2), panel_reads.RULES
            ):
                name = f"b{b}_{k}sites"
                old = saved[s, name, str(rep), rule, "120", str(times[-1]), view]
                a, z = [data[s, rep, rule, b, k, t] for t in (120, times[-1])]
                rows = [tuple(r.values()) for r in m.example(a, z)]
                early, late, all_mask = completions.prepare(
                    rows, ordered=view == "count"
                )
                for drop in (False, True):
                    out = completions.bound(early, late, all_mask if drop else None)
                    wins, losses = out["guaranteed_wins"], out["loss_ceiling"]
                    require(
                        early.n == a.total
                        and late.n == z.total
                        and wins + losses <= a.total * z.total,
                        "Support",
                    )
                    if not drop:
                        require(
                            int(old["forced_pairs"]) == out["fixed_pairs"]
                            and int(old["wins"]) <= wins
                            and int(old["losses"]) >= losses
                            and float(old["lower"])
                            <= out["lower"] + 1 / completions.BASIS + 1e-9,
                            "Bound failed to refine previous check",
                        )

                    def evidence(depth=1):
                        return matching.log_evidence(
                            wins, losses, a.total, z.total, depth=depth
                        )

                    tech = evidence() if not drop else None
                    yield dict(
                        series=s,
                        design=name,
                        rep=rep,
                        method=rule,
                        view=view,
                        exclude=int(drop),
                        **out,
                        adjusted_lower=out["lower"] - float(old["zero_hi"]),
                        log_e=tech,
                        log_tenth=evidence(0.1) if not drop else None,
                        technical=int(tech > log(m.FAMILY / m.ALPHA))
                        if not drop
                        else None,
                    )


def describe(records):
    for series, view, drop in product(time_source.LEVELS, m.VIEWS, (0, 1)):
        rows = [
            r
            for r in records
            if (series, view, drop) == (r["series"], r["view"], r["exclude"])
        ]
        focal = [r for r in rows if r["design"] == m.FOCUS]
        require(len(focal) == 4 and len(rows) == 48, "Focal subset")

        def all_four(r):
            return all(z["decision"] == "positive" for z in rows if z["design"] == r)

        yield dict(
            series=series,
            view=view,
            exclude=drop,
            lowest=min(r["lower"] for r in focal),
            reachable=min(r["attained"] for r in focal),
            max_width=max(r["attained"] - r["lower"] for r in focal),
            adjusted=min(r["adjusted_lower"] for r in focal),
            positive=sum(r["decision"] == "positive" for r in focal),
            can_reverse=sum(r["decision"] == "negative_possible" for r in focal),
            all_tech=sum(r["technical"] for r in rows) if not drop else None,
            focal_tech=sum(r["technical"] for r in focal) if not drop else None,
            designs_positive=sum(all_four(d) for d in {r["design"] for r in rows}),
        )


def reversals():
    """Keep Y fixed in two possible worlds. Only missing edge marks vary."""
    data = m.projected("individual")
    for rule in panel_reads.RULES:
        a, z = [data["control", 1, rule, 1, 7, t] for t in (120, 1440)]
        rows = [tuple(r.values()) for r in m.example(a, z)]
        left, right, _ = completions.prepare(rows)
        record = {}
        adverse = completions.feasible(left, right, record=record)
        zeros = completions.ratio_parts(left.fill(left.begin), right.fill(right.begin))
        require(adverse[0] < 0 < zeros[0], "Missing reversal")
        for side, s in [("early", left), ("late", right)]:
            for (key, y), n in zip(record[side], s.amount, strict=True):
                yield dict(
                    method=rule,
                    side=side,
                    pattern=key,
                    outcome=y,
                    count=int(n),
                    first=key.replace("?", "0"),
                    second=record[side][key, y],
                )
        print(rule, "identical outcomes", zeros, adverse)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    items = list(panels())
    summaries = list(describe(items))
    for stem, data in [
        ("consistent", items),
        ("consistent_summary", summaries),
        ("reversal", list(reversals())),
    ]:
        table(stem, data, args.write, directory=RESULTS)
    for z in summaries:
        print(
            z["series"],
            z["view"],
            z["exclude"],
            "minimum [%.4f, %.4f]" % (z["lowest"], z["reachable"]),
            "signs",
            z["positive"],
            "possible reversals",
            z["can_reverse"],
        )


if __name__ == "__main__":
    main()
