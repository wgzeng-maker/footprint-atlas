"""Archive replay in whole-number counts, independent of the matrix implementation."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from hidden.audit import unpack
from patches.tables import emit, require

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
BLOCKS = ("pilot", "second", "third")
MASK = 2**64 - 1


def tables(panel, tags, places, batch):
    columns = []
    for t in tags:
        col = {}
        for p in places:
            word = (panel[t][p] >> (64 * batch)) & MASK
            col[p] = (word, word.bit_count())
        columns.append(col)
    return columns


def rank(bounds):
    """Independent special-case formula in units of one quarter draw."""
    # Twice the two-version uniform error equals the smaller of four
    # alternating changes. All other sign patterns have a zero lower bound.
    cheap = 0
    for p, r in combinations(bounds, 2):
        dif = [b - a for a, b in zip(p, r)]
        if (
            min(dif[::2]) > 0
            and max(dif[1::2]) < 0
            or max(dif[::2]) < 0
            and min(dif[1::2]) > 0
        ):
            cheap = max(cheap, 2 * min(map(abs, dif)))
    if len(bounds) < 4:
        return cheap, cheap
    # Cells are 00,01,11,10 so the strip signs alternate.
    v = [(d + c, d + b, d) for a, b, d, c in bounds]
    x1, x2 = sorted(x for x, y, q in v)[1:3]
    y1, y2 = sorted(y for x, y, q in v)[1:3]

    # With four points the obstructing lower and upper envelopes can be
    # computed by direct sorting of the four projected observations.
    def lower(x, y):
        return max(q - max(xi - x, 0) - max(yi - y, 0) for xi, yi, q in v)

    def upper(x, y):
        return min(q + max(x - xi, 0) + max(y - yi, 0) for xi, yi, q in v)

    return cheap, max(
        cheap, lower(x1, y2) + lower(x2, y1) - upper(x1, y1) - upper(x2, y2)
    )


def at(cols, i, j):
    counts = []
    for g in cols:
        (a, x), (b, y) = g[i], g[j]
        both = (a & b).bit_count()
        counts.append((64 - x - y + both, y - both, both, x - both))
    return counts


def search(panel, site, tags):
    grid = [p for p in panel["WT"] if abs(p - site) > 5]
    variants = ["WT"] + tags
    pairs = list(combinations(grid, 2))
    stats = {}
    extra = {}
    direct = None
    for k, name in enumerate(BLOCKS):
        groups = tables(panel, variants, grid, k)
        errors = []
        cheap_positive = 0
        for i, j in pairs:
            counts = at(groups, i, j)
            if k == 0:
                for a, b in combinations(range(1, len(variants)), 2):
                    h = counts[a]
                    g = counts[b]
                    z = g[0] + g[2] - h[0] - h[2]
                    key = (-abs(z), a, b, i, j, z)
                    if direct is None or key < direct:
                        direct = key
            two, full = rank(counts)
            cheap_positive += int(two > 0)
            if full > two:
                errors.append((two - full, i, j, two, full))
                extra.setdefault((i, j), {})[name] = (two, full)
        stats[name + "_pair"] = cheap_positive
        stats[name + "_extra"] = len(errors)
        stats[name + "_new"] = sum(e[3] == 0 for e in errors)
    first = (
        min(
            (v["pilot"][0] - v["pilot"][1], i, j)
            for (i, j), v in extra.items()
            if "pilot" in v
        )
        if stats["pilot_extra"]
        else None
    )
    stats["rank_left"] = first[1] if first else ""
    stats["rank_right"] = first[2] if first else ""
    if first:
        _, i, j = first
        for k, name in enumerate(BLOCKS):
            a, b = rank(at(tables(panel, variants, grid, k), i, j))
            stats[name + "_two"] = a
            stats[name + "_shared"] = b
    else:
        for name in BLOCKS:
            stats[name + "_two"] = stats[name + "_shared"] = ""
    _, a, b, i, j, z = direct
    changes = []
    for k in range(3):
        rows = at(tables(panel, variants, grid, k), i, j)
        u, v = rows[a], rows[b]
        changes.append(v[0] + v[2] - u[0] - u[2])
    sign = 1 if z >= 0 else -1
    return dict(
        sites=len(grid),
        pairs=len(pairs),
        first=variants[a],
        other=variants[b],
        left=i,
        right=j,
        pilot=z,
        second=changes[1],
        third=changes[2],
        nominated=int(abs(z) >= 7),
        repeated=int(min(sign * t for t in changes) >= 7),
        **stats,
    ), extra


def run(write=False):
    raw = unpack()
    results = []
    contrasts = []
    sizes = Counter()
    for w, panel in sorted(raw.items()):
        by_base = defaultdict(list)
        for tag in sorted(panel):
            if tag != "WT" and "+" not in tag:
                require(panel[tag].keys() == panel["WT"].keys(), "Mismatched grids")
                by_base[int(tag[1:-1])].append(tag)
        for p, tags in sorted(by_base.items()):
            sizes[1 + len(tags)] += 1
            if len(tags) == 1:
                continue
            scored, extra = search(panel, p, tags)
            results.append(dict(window=w, site=p, versions=1 + len(tags), **scored))
            if extra:
                for (i, j), tally in sorted(extra.items()):
                    for name, (two, full) in tally.items():
                        contrasts.append(
                            dict(
                                window=w,
                                site=p,
                                left=i,
                                right=j,
                                batch=name,
                                two=two,
                                shared=full,
                            )
                        )
    require(sizes == {2: 310, 3: 153, 4: 42}, "Archive changed")
    emit("positions.csv", results, write, OUT)
    if contrasts:
        emit("extra.csv", contrasts, write, OUT)
    else:
        require(not (OUT / "extra.csv").exists(), "Unexpected extra panels")
    print(sizes)
    for n in (3, 4):
        z = [r for r in results if r["versions"] == n]
        print(
            n,
            {
                k: sum(r[k] for r in z)
                for k in (
                    "pairs",
                    "nominated",
                    "repeated",
                    *(b + "_" + s for b in BLOCKS for s in ("pair", "extra", "new")),
                )
            },
        )
    print("Extra by batch", Counter(r["batch"] for r in contrasts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
