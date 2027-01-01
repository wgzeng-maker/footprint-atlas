"""Exact cost of discarding sites before a scan on the same measured grid."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb
from statistics import median

from .flags import OUT, coordinates, data, emit, require, unpack

TRIALS = (("first16", 0), ("last16", 48))


def peaks(values, keep):
    """Mean subset maximum and probability of keeping any maximum, with all ties."""
    counts = Counter(values)
    n = sum(counts.values())
    require(1 <= keep <= n, "Require a nonempty subset of the given positions")
    denom = comb(n, keep)
    cum = before = total = 0
    for v, size in sorted(counts.items()):
        cum += size
        new = comb(cum, keep)
        total += v * (new - before)
        last = new - before
        before = new
    return F(total, denom), F(last, denom)


def triples(nodes, edges):
    """Number of three-site subsets containing at least one edge."""
    linked = {i: set() for i in nodes}
    require(len(linked) >= 3, "Require three sites")
    for i, j in edges:
        require(i in linked and j in linked and i != j, "Unknown edge")
        require(j not in linked[i], "Repeated edge")
        linked[i].add(j)
        linked[j].add(i)
    pairs = sum(comb(len(g), 2) for g in linked.values())
    # A triangle contributes six oriented edges.
    closed = sum(len(g & linked[k]) for g in linked.values() for k in g)
    require(closed % 6 == 0, "Triangle count")
    return len(edges) * (len(linked) - 2) - pairs + closed // 6


def trial(x, y, pos, start):
    mask = 65535 << start
    return {p: abs((x[p] & mask).bit_count() - (y[p] & mask).bit_count()) for p in pos}


def pick(score):
    return tuple(sorted(sorted(score, key=lambda p: (-score[p], p))[:3]))


def profiles():
    panel = unpack()
    grouped = defaultdict(list)
    chosen = defaultdict(set)
    for r in data(OUT / "delivery_edits.csv.gz"):
        if r["mode"] == "base" and r["advanced"] == "1":
            chosen[r["trial"]].add(r["edit"])
    flags = {}
    for r in data(OUT / "flags.csv.gz"):
        edit = r["edit"]
        w, t = edit.split("-")
        grouped[w, int(t[1:-1])].append(t)
        flags[edit] = r
    hit = defaultdict(list)
    for e in data(OUT / "pairs.csv.gz"):
        b, c = int(e["b"]), int(e["c"])
        require(b * c > 0, "Different directions")
        hit[e["edit"]].append((int(e["left"]), int(e["right"]), min(abs(b), abs(c))))
    maxima = []
    subs = []
    for (w, p), tags in sorted(grouped.items()):
        key = [f"{w}-{t}" for t in tags]
        z = panel[w]
        pos = coordinates(z, tags[0])
        require(all(pos == coordinates(z, t) for t in tags), "Mismatched site lists")
        require(all(len(pos) == int(flags[e]["sites"]) for e in key), "Different sizes")
        scores = {t: {} for t in tags}
        for name, start in TRIALS:
            for t in tags:
                scores[t][name] = trial(z["WT"], z[t], pos, start)
            peak = [max(scores[t][name][q] for t in tags) for q in pos]
            advanced = {e in chosen[name] for e in key}
            require(len(advanced) == 1, "Incomplete group")
            maxima.append(
                dict(
                    trial=name,
                    window=w,
                    site=p,
                    sites=len(pos),
                    letters=len(tags),
                    advanced=int(advanced.pop()),
                    values=peak,
                )
            )
        for tag, e in zip(tags, key):
            picks = {name: pick(scores[tag][name]) for name, _ in TRIALS}
            for cutoff in (10, 15, 20):
                edges = {(i, j) for i, j, m in hit[e] if 100 * m >= 64 * cutoff}
                require(len(edges) == int(flags[e][f"pair{cutoff}"]), "Flag mismatch")
                row = dict(
                    window=w,
                    edit=e,
                    cutoff=cutoff,
                    sites=len(pos),
                    pairs=len(edges),
                    triples=triples(pos, edges),
                )
                for name, picked in picks.items():
                    row[name + "_sites"] = "|".join(map(str, picked))
                    row[name] = int(any(i in picked and j in picked for i, j in edges))
                subs.append(row)
    return maxima, subs


def as_text(v):
    return "" if v is None else f"{float(v):.8f}"


def average(xs):
    xs = list(xs)
    return F(sum(xs), len(xs)) if xs else None


def rate_row(label, groups, trial_name, m):
    return dict(
        window=label,
        trial=trial_name,
        windows=len({r["window"] for r in groups}),
        bases=len(groups),
        single=sum(r["letters"] == 1 for r in groups),
        double=sum(r["letters"] == 2 for r in groups),
        triple=sum(r["letters"] == 3 for r in groups),
        smallest=min(r["sites"] for r in groups),
        largest=max(r["sites"] for r in groups),
        depth=m,
        advanced=sum(r["advanced"] for r in groups),
        full_pp=as_text(100 * average(F(max(r["values"]), 16) for r in groups)),
        thinned_pp=as_text(100 * average(F(r["max"], 16) for r in groups)),
        drop_pp=as_text(
            100 * average((max(r["values"]) - r["max"]) / 16 for r in groups)
        ),
        keep=as_text(average(r["keep"] for r in groups)),
        three_pp=as_text(100 * average(F(r["max3"], 16) for r in groups)),
        keep3=as_text(average(r["keep3"] for r in groups)),
    )


def thinning(rows):
    for panel in "RW":
        cohort = [r for r in rows if r["window"].startswith(panel)]
        depth = min(r["sites"] for r in cohort)
        require(depth >= 3, "Insufficient positions")
        for trial_name, _ in TRIALS:
            by_window = defaultdict(list)
            for r in cohort:
                if r["trial"] != trial_name:
                    continue
                r["max"], r["keep"] = peaks(r["values"], depth)
                r["max3"], r["keep3"] = peaks(r["values"], 3)
                by_window[r["window"]].append(r)
            medians = {w: median([r["sites"] for r in g]) for w, g in by_window.items()}
            cut = median(medians.values())
            sub = defaultdict(list)
            for w, g in by_window.items():
                sub[panel].extend(g)
                sub[panel + ("_low" if medians[w] <= cut else "_high")].extend(g)
            for label, g in [*sub.items(), *by_window.items()]:
                yield rate_row(label, g, trial_name, depth)


def detection(rows):
    grouped = defaultdict(list)
    for row in rows:
        w = row["window"]
        for level in (w[0], w):
            grouped[level, row["cutoff"]].append(row)
    for (w, q), g in sorted(grouped.items()):
        flags = [r for r in g if r["pairs"]]
        out = dict(window=w, cutoff=q, edits=len(g), flagged=len(flags))
        for k, field in ((2, "pairs"), (3, "triples")):
            v = [F(r[field], comb(r["sites"], k)) for r in flags]
            out[f"expected{k}"] = as_text(sum(v))
            out[f"retain{k}"] = as_text(average(v))
        for name, _ in TRIALS:
            out[name] = sum(r[name] for r in flags)
        yield out


def run(write=False):
    maxima, subs = profiles()
    opp = list(thinning(maxima))
    hits = list(detection(subs))
    emit("three_sites.csv.gz", subs, write, OUT)
    emit("thinning.csv", opp, write, OUT)
    emit("detection.csv", hits, write, OUT)
    for r in opp:
        if r["window"][-1].isdigit():
            continue
        print(
            *(
                r[k]
                for k in (
                    "window",
                    "trial",
                    "bases",
                    "advanced",
                    "depth",
                    "full_pp",
                    "drop_pp",
                    "keep",
                    "keep3",
                )
            )
        )
    for r in hits:
        if r["window"] in ("R", "W"):
            print(
                *(
                    r[k]
                    for k in (
                        "window",
                        "cutoff",
                        "flagged",
                        "expected3",
                        "first16",
                        "last16",
                    )
                )
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
