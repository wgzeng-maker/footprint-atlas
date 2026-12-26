"""What is gained by retaining spatial information beyond the binding count?"""

import argparse
from collections import defaultdict
from itertools import product
from statistics import fmean
import numpy as np

from activation.extract import SCHEDULE, require
from activation.tables import table
from . import alternate, select, responses, spatial
from .source import DOSES

POINTS = (120, 480, 1440)
SCALES = (0.1, 1.0, 10.0)
STUDIES = ("main", "control")
CONTRASTS = [
    (f"{name}{t}", f"{name}{u}")
    for name in STUDIES
    for t, u in ((480, 120), (1440, 480))
] + [("main1440", "control1440"), ("main1440", "dose1440"), ("control1440", "dose1440")]


def held(name, rep, other, main, scale):
    train = 3 - rep
    fits = {
        t: spatial.references(h, scale)
        for t, h in zip(SCHEDULE, main[train][name], strict=True)
    }
    for series, levels in (("main", SCHEDULE), ("control", POINTS), ("dose", DOSES)):
        for t in levels:
            h = (
                main[rep][name][SCHEDULE.index(t)]
                if series == "main"
                else other[series, name, rep, t]
            )
            reference = (
                spatial.references(other[series, name, train, t], scale)
                if series == "dose"
                else fits[t]
            )
            row = spatial.position_score(h, reference)
            suffix = {}
            for k in ("empirical", "sites", "neighbors", "pairs"):
                suffix[k + "_time_gain"] = (
                    None
                    if series == "dose"
                    else spatial.position_score(h, fits[1440])[k] - row[k]
                )
            yield dict(
                series=series,
                design=name,
                test=rep,
                train=train,
                level=t,
                scale=scale,
                size=int(h.sum()),
                max_gradient=reference[1],
                **row,
                **suffix,
            )


def match(name, rep, other, main):
    samples = {
        f"{s}{t}": (
            main[rep][name][SCHEDULE.index(t)]
            if s == "main"
            else other[s, name, rep, t]
        )
        for s, t in product(STUDIES, POINTS)
    }
    samples["dose1440"] = other["dose", name, rep, 1000]
    all_scores = spatial.standardize(samples)
    for a, b in CONTRASTS:
        for mode, d in (
            ("common", all_scores),
            ("pair", spatial.standardize({a: samples[a], b: samples[b]})),
        ):
            yield dict(
                design=name,
                rep=rep,
                match=mode,
                first=a,
                second=b,
                informative_a=d[a]["informative"],
                informative_b=d[b]["informative"],
                overlap=d[a]["overlap"],
                strata=d[a]["strata"],
                score_a=d[a]["score"],
                score_b=d[b]["score"],
                shift=d[a]["score"] - d[b]["score"] if d[a]["overlap"] > 0 else None,
            )


def sensitivity(name, rep, other, main):
    training, targets = responses.inputs(name, rep, other, main)
    sizes = np.array([[other["dose", name, r, t].sum() for t in DOSES] for r in (1, 2)])
    for label, mask in (
        ("drop_one", np.array(DOSES) != 1),
        ("min500", sizes.min(axis=0) >= 500),
    ):
        require(mask.sum() >= 2, "Not enough doses")
        dose, w, _ = responses.fit_model(
            training[mask], name, 3 - rep, np.array(DOSES)[mask]
        )
        for key, h, ref in targets:
            if key["series"] != "dose":
                yield dict(
                    mask=label,
                    kept=int(mask.sum()),
                    **responses.reconstruction(key, h, ref, dose, w),
                )


def average(data, group, columns):
    groups = defaultdict(list)
    for r in data:
        groups[tuple(r[k] for k in group)].append(r)
    out = []
    for key, d in sorted(groups.items()):
        require(len({r["design"] for r in d}) == len(d) == 12, "Design count")
        row = dict(zip(group, key, strict=True))
        for k in columns:
            row[k] = (
                fmean(r[k] for r in d) if all(r[k] is not None for r in d) else None
            )
        out.append(row)
    return out


def gains(summary):
    for t, k in product(POINTS, ("neighbor_gain", "pair_gain")):
        d = [r for r in summary if r["series"] in STUDIES and r["level"] == t]
        score, control = (
            min(r[k] for r in d if r["series"] == s and r["scale"] == 1)
            for s in STUDIES
        )
        low = min(r[k] for r in d)
        yield dict(
            minute=t,
            comparison=k,
            lower_main=score,
            lower_control=control,
            lowest_sensitivity=low,
            useful=int(score >= 0.01 and low > 0),
        )


def timing(summary):
    offsets = [
        r["shift"]
        for r in summary
        if r["first"].endswith("1440") and r["second"].endswith("1440")
    ]
    largest = max(abs(v) for v in offsets) if None not in offsets else None
    common_mass = min(r["overlap"] for r in summary if r["match"] == "common")
    for early, late in ((120, 480), (480, 1440)):
        d = [
            r
            for r in summary
            if r["first"].endswith(str(late)) and r["second"].endswith(str(early))
        ]
        require(len(d) == 8, "Expected two matches per contrast")
        shifts = [r["shift"] for r in d]
        floor = min(map(abs, shifts)) if None not in shifts else None
        same = floor is not None and (min(shifts) > 0 or max(shifts) < 0)
        yield dict(
            early=early,
            late=late,
            min_mass=common_mass,
            min_shift=floor,
            consistent=int(same),
            max_control=largest,
            priority=int(
                same
                and floor >= 0.02
                and common_mass >= 0.2
                and largest is not None
                and floor > largest
            ),
        )


def run():
    other = alternate.extra()
    main = {r: select.timecourse(r) for r in (1, 2)}
    scores, matched, weak = [], [], []
    for name, rep in product(main[1], (1, 2)):
        for scale in SCALES:
            scores.extend(held(name, rep, other, main, scale))
        matched.extend(match(name, rep, other, main))
        weak.extend(sensitivity(name, rep, other, main))
    means = average(scores, ("series", "level", "test", "scale"), list(scores[0])[8:])
    summary = average(
        matched,
        ("match", "first", "second", "rep"),
        ("informative_a", "informative_b", "overlap", "shift"),
    )
    reduced = []
    for key in ("drop_one", "min500"):
        report, _ = responses.summarize([r for r in weak if r["mask"] == key], [])
        reduced.extend(dict(mask=key, **r) for r in report)
    return {
        "spatial": scores,
        "spatial_means": means,
        "spatial_decision": list(gains(means)),
        "matching": matched,
        "matching_means": summary,
        "timing": list(timing(summary)),
        "dose_checks": weak,
        "dose_means": reduced,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = run()
    for k, v in data.items():
        table(k, v, args.write, directory=select.RESULTS)
    for v in data["spatial_decision"]:
        print(
            f"{v['minute']:4} min    {v['comparison']:14}   minimum gains   {v['lower_main']:+.4f} main   {v['lower_control']:+.4f} control   passes {bool(v['useful'])}"
        )
    for v in data["timing"]:
        print(
            f"{v['late']:4} versus {v['early']:3} min   timing criterion {bool(v['priority'])}"
        )


if __name__ == "__main__":
    main()
