"""How much can each fixed global ranking save while retaining the required outcomes?"""

import argparse
from collections import defaultdict, Counter
from fractions import Fraction as F

from .allocation import priority, source
from .flags import OUT, data, emit, require

FIRST = ("loss", "absolute", "alpha")
EACH = ("all", "individual")
GLOBAL = (*FIRST, *EACH, "motif")
ENDPOINTS = ("pair10", "within_bc", "within_cb")


def required(group, method):
    return (
        *ENDPOINTS,
        *(["primary"] if group == "R" else []),
        *(["held"] if method in FIRST else []),
    )


def order(groups, method, scores=None):
    if method == "individual":
        entries = [((w, p, r["edit"]), [r]) for (w, p), g in groups.items() for r in g]

        def score(item):
            if scores is not None:
                return scores[item[1][0]["edit"]]
            return F(item[1][0]["first16"])
    else:
        entries = groups.items()

        def score(item):
            if scores is not None:
                return scores[source(item[1], method)["edit"]]
            return priority(item[1], method)

    return sorted(sorted(entries, key=lambda item: item[0]), key=score, reverse=True)


def curve(panel, method, flags, cohort, drop, *, scores=None):
    groups = {k: v for k, v in panel.items() if k[0] != drop}
    nwin = len({k[0] for k in groups})
    nedit = sum(map(len, groups.values()))
    full = 128 * (nwin + nedit)
    pilot = (
        0
        if method == "motif"
        else 16 * (nwin + (nedit if method in EACH else len(groups)))
    )
    criteria = required(cohort, method)
    held = set()
    if method in FIRST:
        held = {
            r["edit"]
            for g in groups.values()
            for r in g
            if r["edit"] != source(g, method)["edit"]
        }

    def outcomes(r):
        e = r["edit"]
        for k in ENDPOINTS:
            if int(flags[e][k]):
                yield k
        if int(flags[e]["pair10"]):
            if r["first"] == "0" and cohort == "R":
                yield "primary"
            if e in held:
                yield "held"

    ranked = order(groups, method, scores)
    total = Counter(k for g in groups.values() for r in g for k in outcomes(r))
    taken = Counter()
    win = set()
    sites = set()
    seen = set()

    def record(i):
        cost = pilot + 128 * (len(win) + len(seen))
        ok = all(total[k] > 0 and 10 * taken[k] >= 9 * total[k] for k in criteria)
        row = dict(
            group=cohort,
            omitted=drop,
            method=method,
            prefix=i,
            regions=len(win),
            locations=len(sites),
            edits=len(seen),
            pilot=pilot,
            draws=cost,
            full=full,
            affordable=int(4 * cost <= 3 * full),
            enough=int(ok),
        )
        for k in (*ENDPOINTS, "primary", "held"):
            row[k] = total[k] if k in criteria else ""
            row["keep_" + k] = taken[k] if k in criteria else ""
        return row

    yield record(0)
    for i, (key, g) in enumerate(ranked, 1):
        win.add(key[0])
        sites.add(key[:2])
        for r in g:
            require(r["edit"] not in seen, "Editing a sequence twice")
            seen.add(r["edit"])
            taken.update(outcomes(r))
        yield record(i)
    require(len(seen) == nedit and taken == total, "Incomplete prefix sequence")


def summary(records):
    a = max((r for r in records if r["affordable"]), key=lambda t: t["prefix"])
    b = next((r for r in records if r["enough"]), None)
    require(
        records[0]["pilot"] <= a["draws"]
        and all(
            t["draws"] > s["draws"] and t["enough"] >= s["enough"]
            for s, t in zip(records, records[1:])
        ),
        "Nonmonotone prefix",
    )
    require(
        a["enough"] == int(b is not None and 4 * b["draws"] <= 3 * b["full"]),
        "Incorrect crossing",
    )
    return dict(
        a,
        required_draws=b["draws"] if b else "",
        required_prefix=b["prefix"] if b else "",
    )


def run(write=False):
    pilots = data(OUT / "pilots.csv")
    flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
    saved = []
    table = []
    for group in ("R", "W"):
        groups = defaultdict(list)
        for s in pilots:
            if s["window"].startswith(group):
                groups[s["window"], int(s["offset"])].append(s)
        windows = sorted({w for w, p in groups})
        for method in GLOBAL if group == "R" else EACH:
            bundle = []
            for drop in ["", *windows] if group == "R" else [""]:
                series = list(curve(groups, method, flags, group, drop))
                bundle.append(summary(series))
                if not drop:
                    saved.extend(series)
            table.extend(bundle)
            r = bundle[0]
            print(
                group,
                method,
                r["draws"],
                r["full"],
                *(f"{k} {r['keep_' + k]}/{r[k]}" for k in required(group, method)),
                "minimum",
                r["required_draws"],
                "passes",
                sum(x["enough"] for x in bundle),
                len(bundle),
            )
    emit("frontier.csv", table, write, OUT)
    emit("prefixes.csv.gz", saved, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
