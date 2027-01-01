"""Last ranking stress check. Use either of two disjoint, 16-draw trials."""

import argparse
from fractions import Fraction as F
from collections import defaultdict

from .flags import OUT, data, emit, unpack, require, coordinates
from .frontier import order, curve, summary


def scores(panel, tag, start):
    require(start in (0, 48), "Use a specified 16-draw trial")
    pos = coordinates(panel, tag)
    x, y = panel["WT"], panel[tag]
    mask = 65535 << start
    diff = {p: abs((x[p] & mask).bit_count() - (y[p] & mask).bit_count()) for p in pos}
    peak = min(pos, key=lambda p: -diff[p])
    flips = sorted((((x[p] ^ y[p]) & mask).bit_count() for p in pos), reverse=True)
    return dict(
        mean=F(sum(diff.values()), 16 * len(pos)),
        peak=F(diff[peak], 16),
        flip=F(min(16, sum(flips[:2])), 16),
        left=peak,
    )


def run(write=False):
    pilots = data(OUT / "pilots.csv")
    flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
    raw = unpack()
    records = []
    summaries = []
    for group in ("R", "W"):
        groups = defaultdict(list)
        items = [r for r in pilots if r["window"].startswith(group)]
        for s in items:
            groups[s["window"], int(s["offset"])].append(s)
        windows = sorted({w for w, p in groups})
        for label, start in [("first16", 0), ("last16", 48)]:
            values = {}
            for r in items:
                name = r["edit"]
                w, t = name.split("-")
                values[name] = scores(raw[w], t, start)
                require(values[name]["mean"] == F(r[label]), "Mean differs")
            store = {k: dict(edit=k, trial=label, **v) for k, v in values.items()}
            for policy in (
                ("absolute", "individual") if group == "R" else ("individual",)
            ):
                for metric in ("mean", "peak", "flip"):
                    ranking = {e: (v[metric], v["mean"]) for e, v in values.items()}
                    prefix = order(groups, policy, ranking)
                    results = []
                    for omitted in ["", *windows] if group == "R" else [""]:
                        line = summary(
                            list(
                                curve(
                                    groups,
                                    policy,
                                    flags,
                                    group,
                                    omitted,
                                    scores=ranking,
                                )
                            )
                        )
                        results.append(dict(trial=label, metric=metric, **line))
                    summaries.extend(results)
                    r = results[0]
                    for n, (k, g) in enumerate(prefix, 1):
                        for choice in g:
                            store[choice["edit"]][policy + "_" + metric] = int(
                                n <= r["prefix"]
                            )
                    print(
                        group,
                        label,
                        policy,
                        metric,
                        *(
                            r["keep_" + j]
                            for j in (
                                "pair10",
                                "within_bc",
                                "within_cb",
                                "primary",
                                "held",
                            )
                        ),
                        "passed",
                        sum(t["enough"] for t in results),
                        len(results),
                    )
            if group == "W":
                for row in store.values():
                    for metric in ("mean", "peak", "flip"):
                        row["absolute_" + metric] = ""
            records.extend(store.values())
    emit("local.csv", summaries, write, OUT)
    emit("local_edits.csv.gz", records, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
