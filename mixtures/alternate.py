"""Stress tests of the three-sample result using counts of inferred factors."""

import argparse
import csv
from functools import lru_cache
from itertools import product

import numpy as np

from activation.extract import SCHEDULE, require
from activation.tables import table
from . import geometry, select, source, validate


def extra():
    data = {}
    with (select.ROOT / "additional.csv").open(encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            series = r["series"]
            n = int(r["sites"])
            rep = int(r["name_rep"])
            name = f"b{r['background']}_{n}sites"
            moment = int(r["dose"] if series == "dose" else r["minute"])
            reported = int(r["table_rep"])
            h = np.array(r["patterns"].split("|"), np.int64)
            key = series, name, rep, moment
            require(
                rep in (1, 2)
                and reported == (2 if series == "control" and moment < 120 else rep)
                and len(h) == 1 << n
                and h.min() >= 0
                and h.sum() == int(r["molecules"]) > 0
                and key not in data,
                "Check additional input",
            )
            data[key] = h
    expected = {
        (series, f"b{g}_{n}sites", rep, moment)
        for g, n, rep in product(range(3), range(5, 9), (1, 2))
        for series, moments in (("dose", source.DOSES), ("control", source.OTHER))
        for moment in moments
    }
    require(set(data) == expected, "Incomplete panel")
    return data


@lru_cache(maxsize=4)
def count_map(n):
    return select.bits(n).sum(1).astype(int)


def by_count(h):
    """Aggregate pattern counts without smoothing or normalizing."""
    n = int(h.shape[-1]).bit_length() - 1
    require(1 << n == h.shape[-1] and h.ndim in (1, 2), "Need binary patterns")
    return h @ np.eye(n + 1, dtype=int)[count_map(n)]


def independent(p):
    """Poisson binomial law when each binary site binds independently."""
    p = np.asarray(p, float)
    require(
        p.ndim == 1
        and p.size
        and np.isfinite(p).all()
        and p.min() >= 0
        and p.max() <= 1,
        "Site probabilities",
    )
    hist = np.ones(1)
    for val in p:
        hist = np.convolve(hist, [1 - val, val])
    return hist


def count_witness():
    choices, weights = validate.saved()
    (x,) = (x for x in choices if x["view"] == "counts" and x["study"] == "time")
    require(
        x["design"] == "b2_8sites"
        and (x["a"], x["b"], x["c"]) == ("1", "120", "1440")
        and x["train"] == "1",
        "Selected comparison",
    )
    f = validate.scores_for(x, weights)
    scores = f[:, [2**j - 1 for j in range(9)]]
    require(np.array_equal(scores[:, count_map(8)], f), "Not determined by count")
    return x["design"], scores


def models(h):
    rates, _ = select.view_of(h, "sites")
    obs = geometry.probabilities(by_count(h))
    yield "observed", obs
    yield (
        "equal",
        np.array([independent(np.full(len(row), row.mean())) for row in rates]),
    )
    yield "independent", np.array([independent(row) for row in rates])


def contrast(dist, f, **key):
    margins = geometry.margins(dist @ f.T).reshape(3, 2).min(1)
    return dict(
        **key,
        early_advantage=float(margins[0]),
        middle_advantage=float(margins[1]),
        late_advantage=float(margins[2]),
        minimum=float(margins.min()),
        above_two=int(margins.min() > validate.CUTOFF),
    )


def archive_test(panels, other):
    name, f = count_witness()
    samples = []
    comparisons = []
    for rep, series in panels.items():
        for design, h in series.items():
            if h.shape[1] != 256:
                continue
            obs = geometry.probabilities(by_count(h))
            for model, distributions in models(h):
                for t, size, p, q in zip(
                    SCHEDULE, h.sum(1), obs, distributions, strict=True
                ):
                    k = np.arange(len(p))
                    require(abs((q - p) @ k) < 1e-9, "Mean not matched")
                    samples.append(
                        dict(
                            design=design,
                            rep=rep,
                            minute=t,
                            model=model,
                            molecules=int(size),
                            mean=float(p @ k),
                            variance=float(q @ (k - q @ k) ** 2),
                            zero=float(q[0]),
                            one_to_three=float(q[1:4].sum()),
                            four_plus=float(q[4:].sum()),
                            tv=float(np.abs(q - p).sum() / 2),
                            probabilities="|".join(f"{a:.12g}" for a in q),
                        )
                    )
                for end in (1440, 2880):
                    positions = [0, 3, SCHEDULE.index(end)]
                    comparisons.append(
                        contrast(
                            distributions[positions],
                            f,
                            series="main",
                            design=design,
                            early_name_rep=rep,
                            late_rep=rep,
                            early=1,
                            middle=120,
                            late=end,
                            model=model,
                        )
                    )
    for tag, rep, start, last in product((1, 2), (1, 2), (10, 30), (480, 1440)):
        h = np.array(
            [
                other["control", name, who, t]
                for who, t in ((tag, start), (rep, 120), (rep, last))
            ]
        )
        for model, d in models(h):
            comparisons.append(
                contrast(
                    d,
                    f,
                    series="control",
                    design=name,
                    early_name_rep=tag,
                    late_rep=rep,
                    early=start,
                    middle=120,
                    late=last,
                    model=model,
                )
            )
    return samples, comparisons


def across_designs(panels):
    rows = []
    for name, h in panels[1].items():
        a = geometry.probabilities(by_count(h[[0, 3, 5]]))
        _, f = geometry.triangle(a)
        for rep in (1, 2):
            d = geometry.probabilities(by_count(panels[rep][name][[0, 3, 5]]))
            rows.append(contrast(d, f, design=name, rep=rep))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    panels = {i: select.timecourse(i) for i in (1, 2)}
    samples, checks = archive_test(panels, extra())
    designs = across_designs(panels)
    for k, data in (("peaks", samples), ("alternatives", checks), ("designs", designs)):
        table(k, data, args.write, directory=select.RESULTS)
    for row in samples:
        if (
            row["design"] == "b2_8sites"
            and row["rep"] == 2
            and row["minute"] in (1, 120, 1440)
        ):
            print(
                f"{row['model']:<13} {row['minute']:4} min   1 to 3 {row['one_to_three']:6.2%}   histogram distance {row['tv']:6.2%}"
            )
    for series in ("main", "control"):
        d = [
            r
            for r in checks
            if r["series"] == series
            and r["model"] == "observed"
            and r["design"] == "b2_8sites"
        ]
        print(
            series,
            sum(x["above_two"] for x in d),
            "of",
            len(d),
            "pairings above two points with frozen counts",
        )
    print(
        sum(x["above_two"] for x in designs if x["rep"] == 2),
        "of 12 designs above two points in replicate 2 with own scores",
    )


if __name__ == "__main__":
    main()
