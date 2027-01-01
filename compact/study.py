"""Minimum summaries of all same-direction agreement flags. Held bases remain separate."""

from collections import defaultdict
from pathlib import Path
import argparse
import csv
import gzip

from footprint_atlas.cover import minimum
from triage.flags import OUT as SOURCE, data, emit, require

from .site_cover import smallest

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"


def observations():
    result = {}
    with gzip.open(HERE.parent / "footprint_atlas/mouse.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            raw = bytes.fromhex(r["calls"])
            sites = list(map(int, r["sites"].split("|")))
            n = int(r["rows"])
            require(len(raw) == len(sites) * n and max(raw) <= 2, "Corrupt observation")
            result[r["window"]] = (
                n,
                {
                    p: int.from_bytes(
                        bytes(t != 0 for t in raw[j :: len(sites)]), "little"
                    )
                    for j, p in enumerate(sites)
                },
            )
    return result


def supports():
    observed = observations()
    edge = defaultdict(dict)
    for r in data(SOURCE / "pairs.csv.gz"):
        key = r["edit"]
        w = key.split("-")[0]
        i, j, b, c = (int(r[k]) for k in ("left", "right", "b", "c"))
        require(
            b * c > 0 and i < j and (key, i, j) not in edge[w],
            "Invalid or duplicate flag",
        )
        edge[w][key, i, j] = b, c
    for w, (n, z) in sorted(observed.items()):
        links = edge[w]
        weight = {(i, j): (z[i] & z[j]).bit_count() for k, i, j in links}
        yield w, n, links, weight


def targets(links, q, signed):
    need = defaultdict(set)
    for (k, i, j), (b, c) in links.items():
        if 100 * min(abs(b), abs(c)) >= 64 * q:
            sign = (1 if b > 0 else -1) if signed else 0
            need[k, sign].add((i, j))
    return dict(sorted(need.items()))


def offset(key):
    return int(key.split("-")[1][1:-1])


def exact(needs, quality):
    display = minimum(needs, quality)
    require(display.exact, "Incomplete minimum search")
    require(
        all(options.intersection(display.selected) for options in needs.values()),
        "Target lost",
    )
    return display


def held(base, needs, quality):
    test = {k: o for k, o in needs.items() if offset(k[0]) == base}
    train = {k: o for k, o in needs.items() if k not in test}
    result = exact(train, quality)
    union = set().union(*train.values())
    for (key, sign), flags in test.items():
        any_match = bool(result.possible & flags)
        chosen = bool(flags.intersection(result.selected))
        every = False
        if chosen:
            avoid = {k: o - flags for k, o in train.items()}
            every = not all(avoid.values()) or len(
                exact(avoid, quality).selected
            ) > len(result.selected)
        seen = bool(union & flags)
        require(every <= chosen <= any_match <= seen, "Inconsistent retention bounds")
        yield dict(
            site=base,
            edit=key,
            sign=sign,
            train=len(train),
            used=len(result.selected),
            union=len(union),
            flags=len(flags),
            every=int(every),
            retained=int(chosen),
            possible=int(any_match),
            shared=int(seen),
        )


def summary(items):
    out = []
    for (cohort, q, signed), g in sorted(items.items()):
        row = dict(
            group=cohort,
            cutoff=q,
            signed=signed,
            windows=len(g),
            nonempty=sum(r["targets"] > 0 for r in g),
        )
        for k in (
            "edits",
            "targets",
            "incidences",
            "readouts",
            "positions",
            "minimum",
            "required",
            "possible",
            "selected_positions",
            "minimum_positions",
            "visible",
            "forced",
            "retained",
            "any",
            "shared",
            "train_empty",
        ):
            row[k] = sum(r[k] for r in g)
        out.append(row)
    return out


def study(write=False):
    cases = []
    witnesses = []
    transfers = []
    groups = defaultdict(list)
    for w, n, links, weight in supports():
        for q in (10, 15, 20):
            for signed in (0, 1):
                needs = targets(links, q, signed)
                display = exact(needs, weight)
                pairs = set().union(*needs.values())
                sites, _ = smallest(needs, display.selected)
                require(
                    all(
                        any(i in sites and j in sites for i, j in g)
                        for g in needs.values()
                    ),
                    "Site cover failed",
                )
                picked = set(display.selected)
                info = dict(window=w, cutoff=q, signed=signed)
                for (key, sign), opts in needs.items():
                    for i, j in sorted(opts & picked):
                        b, c = links[key, i, j]
                        witnesses.append(
                            dict(
                                **info,
                                edit=key,
                                sign=sign,
                                left=i,
                                right=j,
                                b=b,
                                c=c,
                                required=int((i, j) in display.required),
                                both=weight[i, j],
                                original=n,
                            )
                        )
                rows = [
                    dict(**info, **r)
                    for p in sorted({offset(k) for k, s in needs})
                    for r in held(p, needs, weight)
                ]
                require(len(rows) == len(needs), "Held-out totals differ")
                transfers.extend(rows)
                row = dict(
                    **info,
                    edits=len({k for k, s in needs}),
                    targets=len(needs),
                    incidences=sum(map(len, needs.values())),
                    readouts=len(pairs),
                    positions=len({p for edge in pairs for p in edge}),
                    minimum=len(picked),
                    required=len(display.required),
                    possible=len(display.possible),
                    selected_positions=len({p for edge in picked for p in edge}),
                    minimum_positions=len(sites),
                    one_example="|".join(map(str, sites)),
                    visible=sum(len(g & picked) for g in needs.values()),
                    forced=sum(r["every"] for r in rows),
                    retained=sum(r["retained"] for r in rows),
                    any=sum(r["possible"] for r in rows),
                    shared=sum(r["shared"] for r in rows),
                    train_empty=sum(not r["train"] for r in rows),
                )
                cases.append(row)
                groups[w[0], q, signed].append(row)
    totals = summary(groups)
    for r in totals:
        if r["cutoff"] == 10:
            print(r)
    for filename, records in (
        ("windows.csv", cases),
        ("held.csv.gz", transfers),
        ("selected.csv.gz", witnesses),
        ("summary.csv", totals),
    ):
        emit(filename, records, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    study(p.parse_args().write)
