"""Availability and exact outcomes after the original screen. Keep every pilot choice."""

import argparse
from collections import Counter
from patches.tables import data, emit, require
from triage.direct import extras, unpack, counts
from .recount import OUT


def recount(row, extra):
    win, a, b = (row[k] for k in ("window", "first", "other"))
    left, right = int(row["left"]), int(row["right"])
    tags = ["WT", a, b]
    depth = [extra.get((win, t), (0,))[0] for t in tags]
    n = min(depth[1:])
    status = "both" if n else "one" if max(depth[1:]) else "neither"
    result = {
        k: row[k]
        for k in (
            "window",
            "site",
            "left",
            "right",
            "first",
            "other",
            "nominated",
            "repeated",
        )
    }
    result.update(
        availability=status,
        wt_rows=depth[0],
        first_rows=depth[1],
        other_rows=depth[2],
        matched=n,
    )
    require(n % 2 == 0, "Odd reserve depth")
    for t, name, depth_t in zip(tags, ("wt", "first", "other"), depth, strict=True):
        h = (
            counts(extra[win, t][1], left, right, 0, n)
            if n and depth_t >= n
            else [""] * 4
        )
        result.update(
            {name + key: x for key, x in zip(("00", "01", "10", "11"), h, strict=True)}
        )

    def same(tag, start):
        h = counts(extra[win, tag][1], left, right, start, n // 2)
        return h[0] + h[3]

    first = [same(a, k) for k in (0, n // 2)] if n else ["", ""]
    other = [same(b, k) for k in (0, n // 2)] if n else ["", ""]
    pilot = int(row["pilot"])
    direction = (pilot > 0) - (pilot < 0)
    y = [direction * (b - a) for a, b in zip(first, other, strict=True)] if n else []
    result.update(
        first_half1=first[0],
        first_half2=first[1],
        other_half1=other[0],
        other_half2=other[1],
        same_sign_both=int(min(y) > 0) if n and direction else "",
        ten_all=int(10 * sum(y) >= n) if n and direction else "",
        ten_both=int(20 * min(y) >= n) if n and direction else "",
    )
    return result


def run(write=False):
    extra = extras(unpack())
    res = [recount(r, extra) for r in data(OUT / "positions.csv")]
    emit("reserve.csv", res, write, OUT)
    print("Additional draws", Counter(r["availability"] for r in res))
    print(
        "Matched by nominated / repeated / ten both",
        Counter(
            (r["nominated"], r["repeated"], r["ten_both"]) for r in res if r["matched"]
        ),
    )
    print("Base        Two 64-draw checks   Extra rows per letter   Both halves")
    for r in res:
        if r["repeated"] == "1" or r["ten_both"]:
            base = f"{r['window']}-{r['site']}"
            grade = "repeated" if r["repeated"] == "1" else "below cutoff"
            halves = (
                "unavailable"
                if not r["matched"]
                else ("repeated" if r["ten_both"] else "below cutoff")
            )
            print(f"{base:<12}{grade:<22}{r['matched']:>5}                 {halves}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
