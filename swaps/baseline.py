"""DNA contrast at a later collection versus that same contrast at baseline."""

import argparse
from itertools import product
from statistics import fmean
from footprint_atlas import interaction
from footprint_atlas.odds_change import conjunction
from patches.tables import emit, require

from . import audit, links

PRIMARY = ("main", "0", "480")
SETTINGS = (
    PRIMARY,
    ("main", "0", "1440"),
    ("main", "0", "2880"),
    ("pilot", "0", "1440"),
    ("main", "120", "480"),
    ("control", "120", "480"),
)
FACTORS = (2, 4, 8)
VIEWS = ("gapped", "relaxed")
REPS = ("1", "2")


def cells(tables, setting, item, rep, view):
    s, start, end = setting
    b, slot, position = item
    return [
        tables[(s, t, rep, view, b, str(k), str(position))]
        for t, k in product((start, end), (slot - 1, slot))
    ]


def meta(setting, item):
    s, x, y = setting
    return dict(series=s, baseline=x, comparison=y, **links.design(item))


def sample(tables, setting, item, rep, view):
    h = cells(tables, setting, item, rep, view)
    x = [audit.ledger(t) for t in h]
    baseline = links.changes(h[0], h[1])
    later = links.changes(h[2], h[3])
    obs = interaction.observed(x)
    test_folds = setting == PRIMARY and view in VIEWS
    results = dict(interaction.bounds(x, factors=(1, *FACTORS) if test_folds else (1,)))
    test = results[1]
    d = dict(
        **meta(setting, item),
        rep=rep,
        view=view,
        baseline_log=links.fmt(baseline["log_odds"]),
        later_log=links.fmt(later["log_odds"]),
        net_log=links.fmt(later["log_odds"] - baseline["log_odds"]),
        net_joint=links.fmt(later["both"] - baseline["both"]),
        net_within=links.fmt(later["within"] - baseline["within"]),
        min_known=min(sum(v[:4]) for v in x),
        down=links.probability(test.decrease),
        up=links.probability(test.increase),
        called_down=links.probability(obs.decrease),
        called_up=links.probability(obs.increase),
    )
    return d, obs, results


def excludes(scores, n=1):
    # For the positive alternative the test of lambda >= f uses the
    # lower tail at f. Its partner uses the upper tail at 1/f.
    return (
        scores.decrease * 40 * links.FAMILY * n <= 1,
        scores.increase * 40 * links.FAMILY * n <= 1,
    )


def evaluate(tables, setting, item):
    rows = {}
    scores = {}
    called = []
    limits = {f: [] for f in FACTORS}
    for v in audit.VIEWS:
        tests = []
        for r in REPS:
            row, obs, q = sample(tables, setting, item, r, v)
            rows[v, r] = row
            tests.append(q[1])
            if v == "gapped":
                called.append(obs)
            for f in FACTORS:
                if f in q:
                    limits[f].append(q[f])
        scores[v] = conjunction(tests)
    raw = scores["gapped"]
    sign = links.direction(raw)
    passed = sign if sign and sign == links.direction(scores["relaxed"]) else 0

    def mean(col):
        return links.fmt(fmean(float(rows["gapped", r][col]) for r in REPS))

    summary = dict(
        **meta(setting, item),
        called=links.direction(conjunction(called)),
        **{name: links.direction(q) for name, q in scores.items()},
        passed=passed,
        adjusted=links.probability(raw.adjusted(links.FAMILY)),
        rep1=rows["gapped", "1"]["net_log"],
        rep2=rows["gapped", "2"]["net_log"],
        joint=mean("net_joint"),
        within=mean("net_within"),
        net=mean("net_log"),
    )
    bands = []
    if setting == PRIMARY:
        for f, q in limits.items():
            require(len(q) == 4, "Incomplete exclusion family")
            z = conjunction(q)
            a, b = excludes(z)
            c, d = excludes(z, len(REPS))
            bands.append(
                dict(
                    **meta(setting, item),
                    factor=f,
                    high_p=links.probability(z.decrease),
                    low_p=links.probability(z.increase),
                    exclude_high=a,
                    exclude_low=b,
                    both=a and b,
                    simultaneous_high=c,
                    simultaneous_low=d,
                    simultaneous_both=c and d,
                )
            )
    return summary, list(rows.values()), bands


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    tables = audit.local()
    records = []
    details = []
    bounds = []
    for key in SETTINGS:
        for item in links.ALL:
            r, d, b = evaluate(tables, key, item)
            records.append(r)
            details.extend(d)
            bounds.extend(b)
        print(
            *key,
            "  passing",
            sum(bool(r["passed"]) for r in records[-links.FAMILY :]),
            flush=True,
        )
    require(
        len(records) == 972 and len(details) == 7776 and len(bounds) == 486,
        "Incomplete",
    )
    for file, data in (
        ("baseline.csv.gz", records),
        ("baseline_checks.csv.gz", details),
        ("exclude.csv", bounds),
    ):
        emit(file, data, args.write, audit.OUT)


if __name__ == "__main__":
    main()
