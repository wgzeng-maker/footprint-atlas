"""Direct comparisons on the same coordinates. Later checks use fixed pairs and signs."""

import argparse
from collections import Counter
from itertools import combinations
from .flags import MASK, OUT, ROOT, coordinates, data, emit, require, unpack


def extras(raw):
    extra = {}
    for r in data(ROOT.parent / "hidden/extra.csv.gz"):
        w, tag, n = r["window"], r["version"], int(r["n"])
        positions = list(raw[w]["WT"])
        nbits = len(positions) * n
        packed = int.from_bytes(bytes.fromhex(r["calls"]), "little")
        require(
            packed.bit_length() <= nbits and (w, tag) not in extra,
            "Invalid extra archive",
        )
        line = f"{packed:0{nbits}b}"[::-1]
        extra[w, tag] = (
            n,
            {
                p: int(line[j :: len(positions)][::-1], 2)
                for j, p in enumerate(positions)
            },
        )
    return extra


def counts(x, i, j, start=0, n=64):
    mask = (1 << n) - 1
    left, right = (x[p] >> start & mask for p in (i, j))
    return (
        (mask ^ (left | right)).bit_count(),
        (right & ~left).bit_count(),
        (left & ~right).bit_count(),
        (left & right).bit_count(),
    )


def join(h):
    return "|".join(map(str, h))


def agree(x, i, j, start, n):
    return n - (((x[i] ^ x[j]) >> start) & ((1 << n) - 1)).bit_count()


def erosion(before, after):
    """Twice the minimum number of exceptions in the one-way shift matching."""
    _, b, c, d = before
    _, f, g, h = after
    return max(0, abs(f + g - b - c) - abs(g + h - c - d) - abs(f + h - b - d))


def contrast(source, target, i, j):
    z = (source[i] ^ source[j]) >> 64
    y = (target[i] ^ target[j]) >> 64
    return (z & MASK).bit_count() - (y & MASK).bit_count(), (z >> 64).bit_count() - (
        y >> 64
    ).bit_count()


def above(b, c):
    return b * c > 0 and min(abs(b), abs(c)) >= 7


def full_test(panel, one, two):
    require(one[1:-1] == two[1:-1] and one != two, "Expected two letters at one base")
    pos = coordinates(panel, two)
    require(pos == coordinates(panel, one), "Different measurement contexts")
    wt, x, y = panel["WT"], panel[one], panel[two]
    n_direct = 0
    selected = []
    for i, j in combinations(pos, 2):
        vb, vc = contrast(x, y, i, j)
        n_direct += int(above(vb, vc))
        b, c = contrast(wt, y, i, j)
        if not above(b, c):
            continue
        direct = int(above(vb, vc) and vb * b > 0)
        small = int(bool(direct and max(abs(b - vb), abs(c - vc)) <= 3))
        exc = [erosion(counts(wt, i, j, k), counts(y, i, j, k)) for k in (64, 128)]
        selected.append(
            dict(
                left=i,
                right=j,
                b=b,
                c=c,
                direct_b=vb,
                direct_c=vc,
                direct=direct,
                small_first=small,
                exception_b=exc[0] // 2,
                exception_c=exc[1] // 2,
            )
        )
    return n_direct, selected


def recheck(extra, w, a, b, cases):
    """Test b versus a at pairs preselected against original. Missing is not failure."""
    if (w, a) not in extra or (w, b) not in extra:
        return 0, {}
    na, x = extra[w, a]
    nb, y = extra[w, b]
    n = min(na, nb)
    require(n % 2 == 0, "Split requires two equal halves")
    results = {}
    for r in cases:
        i, j = r["left"], r["right"]
        sign = 1 if r["b"] > 0 else -1
        h = n // 2
        deltas = [agree(y, i, j, k, h) - agree(x, i, j, k, h) for k in (0, h)]
        results[i, j] = (
            sum(deltas),
            int(10 * sum(deltas) * sign >= n),
            int(all(10 * d * sign >= h for d in deltas)),
        )
    return n, results


def order(r):
    b, c = abs(r["b"]), abs(r["c"])
    return -min(b, c), -b - c, r["left"], r["right"]


def analyze(raw, extra, trial):
    w = trial["window"]
    one, two = (trial[k].split("-")[1] for k in ("source", "target"))
    panel = raw[w]
    n_direct, links = full_test(panel, one, two)
    require(len(links) == int(trial["target_pairs"]), "Wrong target count")
    freq = Counter(r[k] for r in links for k in ("left", "right"))
    best = min(links, key=order) if links else None
    lead = () if best is None else (best["left"], best["right"])
    record = dict(
        source=trial["source"],
        target=trial["target"],
        kept=trial["primary_kept"],
        direct_pairs=n_direct,
        flagged=len(links),
        positions=len(freq),
        max_degree=max(freq.values(), default=0),
        direct_matches=sum(r["direct"] for r in links),
        small_first=sum(r["small_first"] for r in links),
        exceptions_twice=sum(
            r["exception_b"] > 0 and r["exception_c"] > 0 for r in links
        ),
        left=lead[0] if best else "",
        right=lead[1] if best else "",
    )
    for tag, label in (("WT", "original"), (one, "first"), (two, "other")):
        for k, batch in ((64, "b"), (128, "c")):
            record[label + "_" + batch] = (
                join(counts(panel[tag], *lead, k)) if best else ""
            )
    for tag, label in (("WT", "extra"), (one, "extra_direct")):
        n, res = recheck(extra, w, tag, two, links)
        record[label + "_n"] = n
        record[label + "_lead"] = res[lead][0] if n and best else ""
        record[label + "_matched"] = (
            sum(v[1] for v in res.values()) if n and best else ""
        )
        record[label + "_split"] = sum(v[2] for v in res.values()) if n and best else ""
        for p in links:
            k = p["left"], p["right"]
            p[label + "_n"] = n
            for col, x in zip(
                ("difference", "matched", "split"), res.get(k, ("", "", ""))
            ):
                p[label + "_" + col] = x
    return record, [
        dict(source=trial["source"], target=trial["target"], **r) for r in links
    ]


def run(write=False):
    raw = unpack()
    extra = extras(raw)
    out = []
    pairs = []
    for r in data(OUT / "substitutions.csv.gz"):
        if r["first"] == "1":
            record, links = analyze(raw, extra, r)
            out.append(record)
            pairs.extend(links)
    require(len(out) == 236, "Unexpected comparison count")
    emit("direct.csv", out, write, OUT)
    emit("fixed_pairs.csv.gz", pairs, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
