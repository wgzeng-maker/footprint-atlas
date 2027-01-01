"""Which selected signs have evidence at exactly the same pair after the screen?"""

from collections import defaultdict
import argparse
from triage.direct import counts, extras, agree
from triage.flags import data, emit, unpack, require, OUT as TRIAGE
from letters.noise import deltas, lower
from .study import OUT


def further(extra, w, tag, i, j):
    if (w, tag) not in extra or (w, "WT") not in extra:
        return None
    n = min(extra[w, k][0] for k in ("WT", tag))
    require(n > 0 and n % 16 == 0, "Unexpected extra depth")
    ref, alt = [extra[w, k][1] for k in ("WT", tag)]
    y = tuple(
        agree(alt, i, j, h, n // 2) - agree(ref, i, j, h, n // 2) for h in (0, n // 2)
    )
    return n, *y


def again(t, s):
    if not t:
        return "", ""
    n, a, b = t
    return int(10 * s * (a + b) >= n), int(20 * min(s * a, s * b) >= n)


def run(write=False):
    selected = [
        r
        for r in data(OUT / "selected.csv.gz")
        if r["cutoff"] == "10" and r["signed"] == "1"
    ]
    alternatives = data(TRIAGE / "pairs.csv.gz")
    pool = 2 * sum(int(r["pairs"]) for r in data(TRIAGE / "flags.csv.gz"))
    extra = extras(unpack())
    same = defaultdict(list)
    for h in alternatives:
        key = h["edit"]
        w, t = key.split("-")
        s = 1 if int(h["b"]) > 0 else -1
        pair = int(h["left"]), int(h["right"])
        same[key, s].append(again(further(extra, w, t, *pair), s))
    results = []
    grouped = defaultdict(list)
    for r in selected:
        w, k = r["window"], r["edit"]
        tag = k.split("-")[1]
        i, j, s = int(r["left"]), int(r["right"]), int(r["sign"])
        more = further(extra, w, tag, i, j)
        ten, both = again(more, s)
        detail = dict(
            n="",
            first="",
            second="",
            ten=ten,
            both=both,
            wt="",
            alt="",
            row="",
            block="",
            row_all="",
            block_all="",
        )
        if more:
            n, a, b = more
            x, y = [extra[w, t][1] for t in ("WT", tag)]
            scores = deltas(x, y, i, j, s, 0, n)
            require(s * sum(scores) == a + b, "Mismatched signs")
            detail.update(
                n=n,
                first=a,
                second=b,
                wt="|".join(map(str, counts(x, i, j, 0, n))),
                alt="|".join(map(str, counts(y, i, j, 0, n))),
            )
            for key, block in [("row", 1), ("block", 16)]:
                detail[key] = lower(scores, block, len(selected))
                detail[key + "_all"] = lower(scores, block, pool)
        z = dict(edit=k, sign=s, left=i, right=j, **detail)
        grouped[k, s].append(z)
        results.append(z)
    require(same.keys() == grouped.keys(), "Lost direction")
    summaries = []
    for cohort in "RW":
        sets = {key: v for key, v in grouped.items() if key[0].startswith(cohort)}
        available = {key: v for key, v in sets.items() if v[0]["n"]}
        rows = [r for v in available.values() for r in v]
        row = dict(
            group=cohort,
            targets=len(sets),
            tested=len(available),
            links=sum(map(len, sets.values())),
            available=len(rows),
            family=len(selected),
            all_signed=pool,
        )
        for index, label in enumerate(("ten", "both")):
            row[label] = sum(r[label] for r in rows)
            row[label + "_targets"] = sum(
                any(r[label] for r in group) for group in available.values()
            )
            row[label + "_any"] = sum(
                any(t[index] for t in same[key]) for key in available
            )
        for label in ("row", "block", "row_all", "block_all"):
            for limit in (0, 10):
                row[label + str(limit)] = sum(r[label] >= limit for r in rows)
        summaries.append(row)
        print(row)
    emit("extra.csv", results, write, OUT)
    emit("extras.csv", summaries, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
