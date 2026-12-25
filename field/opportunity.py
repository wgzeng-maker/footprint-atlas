"""Apply the unchanged Fiber-seq site-opportunity test to the new chromosomes."""

import argparse
from collections import defaultdict, Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from run import HERE, RESULTS, SELECTION, decode, encode
from signals import check


def rebuild(cache):
    sys.path.insert(0, str(HERE.parent / "fiber"))
    from panel import select
    from extract import readback, digest
    from targets import opportunity, values, by_class, difference, CATEGORIES, N

    seen = Counter()
    sets = defaultdict(list)
    rng = np.random.default_rng(19224)
    raw = (cache / "fresh.json").read_bytes()
    check(sha256(raw).hexdigest() == SELECTION, "Wrong selection")
    for k, (region, c, x, a, b) in enumerate(json.loads(raw), 1):
        data = readback(cache, region)
        check(str(data["site_sha"]) == digest(f"{c}:{x}:{a}:{b}"), "Unexpected target")
        stats, item = select(data)
        if not stats["pass"]:
            continue
        label = opportunity(item["seqs"])
        seen[label] += 1
        val = values(item, rng, N)
        if val is not None:
            sets[label].append(val.copy())
        if k % 50 == 0:
            print(k, "regions visited", flush=True)
    check(seen.total() == 258, "Unexpected panel size")
    return [by_class(k, sets[k], seen[k]) for k in CATEGORIES] + [difference(sets)]


def verify(rows):
    check(
        [r["opportunity"] for r in rows]
        == ["neither", "one", "both", "neither_minus_any"],
        "Unexpected classes",
    )
    check(sum(int(r["regions"]) for r in rows[:3]) == 258, "Wrong panel size")
    for r in rows[:3]:
        check(int(r["used"]) <= int(r["regions"]), "Unsupported members")
        if int(r["used"]) < 5:
            check(r["decision"] == "insufficient", "Too few regions")
            continue
        p = (int(r["extreme"]) + 1) / 20000
        check(
            int(r["draws"]) == 19999 and abs(float(r["p"]) - p) < 1e-13,
            "Wrong tail area",
        )
        check(abs(float(r["adjusted"]) - min(1, p * 3)) < 1e-13, "Wrong correction")
        check(
            (r["decision"] == "agreement")
            == (p < 0.05 / 3 and float(r["omit_low"]) > 0),
            "Omission rule changed",
        )
    c = rows[3]
    check(
        int(c["left"]) == int(rows[0]["used"])
        and int(c["right"]) == sum(int(r["used"]) for r in rows[1:3]),
        "Incorrect comparison",
    )
    if c["mean"] and all(r["mean"] for r in rows[:3]):
        other = sum(float(r["mean"]) * int(r["used"]) for r in rows[1:3]) / int(
            c["right"]
        )
        check(
            abs(float(rows[0]["mean"]) - other - float(c["mean"])) < 1e-14,
            "Changed contrast",
        )
        positive = min(float(c[k]) for k in ("lower", "omit_low")) > 0
        negative = max(float(c[k]) for k in ("upper", "omit_high")) < 0
        check(
            c["decision"]
            == ("positive" if positive else "negative" if negative else "unclear"),
            "Wrong contrast decision",
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.out and not a.cache:
        p.error("New tables need the measured calls")
    path = RESULTS / "opportunity.csv"
    if a.cache:
        rows = rebuild(a.cache)
        blob = encode(rows, fields=list(dict.fromkeys(k for r in rows for k in r)))
    else:
        blob = path.read_bytes()
    verify(decode(blob))
    if a.out:
        with a.out.open("xb") as f:
            f.write(blob)
    else:
        check(blob == path.read_bytes(), "Different opportunity summary")
    print(blob.decode().strip())


if __name__ == "__main__":
    main()
