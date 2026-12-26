"""Check every pilot score by the agreement bound, with packed integer arithmetic."""

from itertools import combinations
from collections import Counter
from fractions import Fraction as F
from .mouse import read, ROOT, OUT
from recheck import audit, predict
from patches.tables import data, require
from footprint_atlas import thresholds


def signed(x, y):
    """No diagonal signs used. Compare agreements to the sum of marginal moves."""
    a, b, c, d = (F(j, sum(y)) - F(i, sum(x)) for i, j in zip(x, y, strict=True))
    agreement = a + d
    excess = abs(agreement) - abs(b + d) - abs(c + d)
    return (1 if agreement > 0 else -1) * max(0, excess) / 2


def pick(u, v, sites):
    left = audit.columns(u, sites, "pilot")
    right = audit.columns(v, sites, "pilot")
    diff = [abs(y[1] - x[1]) for x, y in zip(left, right, strict=True)]
    best = 0
    candidates = 0
    choice = None
    for i, j in combinations(range(len(sites)), 2):
        d = (left[i][0] ^ left[j][0]).bit_count() - (
            right[i][0] ^ right[j][0]
        ).bit_count()
        excess = abs(d) - diff[i] - diff[j]
        if excess > 0:
            candidates += 1
            if excess > best:
                best = excess
                choice = (sites[i], sites[j])
    return candidates, choice


def compare(r, k, original, wt, alt, expected):
    h = r[k]
    if expected is None:
        require(h["grade"] == "none" and "left" not in h, "Unexpected selection")
        return
    i, j = expected
    require(expected == (h["left"], h["right"]), "Wrong pair")
    marks = Counter(zip(original[i], original[j], strict=True))
    cells = [
        marks[a, b]
        for a, b in (
            (1, 1),
            (1, 2),
            (2, 1),
            (2, 2),
            (1, 0),
            (2, 0),
            (0, 1),
            (0, 2),
            (0, 0),
        )
    ]
    require(cells == h["original"], "Incorrect original support")
    blocks = []
    v = []
    for which, xy in zip(("pilot", "second", "third"), h["blocks"], strict=True):
        x, y = [list(predict.bits(t, i, j, which)) for t in (wt, alt)]
        require(
            xy == [x, y] and sum(x) == sum(y) == 64,
            "Counts do not match packed columns",
        )
        blocks.append(xy)
        v.append(signed(x, y))
        f = thresholds.matching(x, y)
        require(F(f.exceptions, 64) == abs(v[-1]), "Wrong number of exceptions")
    a, b, c = blocks
    bc, cb = signed(b[0], c[1]), signed(c[0], b[1])
    require((bc, cb) == (h["cross_bc"], h["cross_cb"]), "Crossed effects")
    require(h["exception_twice"] == (v[1] * v[2] > 0), "Check sign")
    same = all(v[0] * m > 0 for m in v[1:])
    cross = all(v[0] * m > 0 for m in (bc, cb))
    require(h["same_sign"] == same and h["crossed"] == cross, "Pilot direction")
    if k == "exception":
        grade = "lost" if not same else "crossed" if cross else "passed"
        require(h["grade"] == grade, "Grade differs")


def raw_sites():
    for r in data(ROOT.parent / "footprint_atlas" / "mouse.csv.gz"):
        ix = list(map(int, r["sites"].split("|")))
        b = bytes.fromhex(r["calls"])
        yield r["window"], {p: b[j :: len(ix)] for j, p in enumerate(ix)}


def verify():
    doc = read()
    d = audit.decode()
    o = dict(raw_sites())
    refs = {
        r["edit"]: r
        for r in data(audit.OUT / "edits.csv.gz")
        if r["selection"] == "pilot" and r["metric"] == "within" and r["minimum"] == "5"
    }
    tests = selected = opportunities = 0
    counts = Counter()
    for r in doc["rows"]:
        e = r["edit"]
        w, tag = e.split("-", 1)
        ref = refs.pop(e)
        wt, alt = d[w]["WT"], d[w][tag]
        moves = [int(k[1:-1]) for k in tag.split("+")]
        sites = sorted(i for i in wt if all(abs(i - k) > 5 for k in moves))
        total = len(sites) * (len(sites) - 1) // 2
        require(
            r["pairs"] == total == int(ref["pairs"])
            and w == r["window"]
            and r["changes"] == moves,
            "Grid",
        )
        candidates, choice = pick(wt, alt, sites)
        require(candidates == r["exception"]["candidates"], "Pilot candidate count")
        compare(r, "exception", o[w], wt, alt, choice)
        expected = (int(ref["left"]), int(ref["right"])) if ref["left"] else None
        compare(r, "within", o[w], wt, alt, expected)
        a = r["within"]
        grade = (
            "both"
            if ref["outcome"] == "linked"
            and ref["second_keep"] == ref["third_keep"] == "both"
            else ref["outcome"]
        )
        require(
            int(ref["candidates"]) == a["candidates"] and grade == a["grade"],
            "Conditional selection",
        )
        if expected:
            require(
                a["keep"]
                == [ref[k + "_keep"] or None for k in ("pilot", "second", "third")],
                "Pair labels",
            )
        selected += bool(expected) + bool(choice)
        tests += total
        if len(moves) == 1:
            opportunities += candidates
            counts["tests"] += total
            counts["selected"] += bool(choice)
            counts["strict"] += grade == "both"
            counts["repeated"] += bool(r["exception"].get("same_sign"))
            counts["crossed"] += bool(r["exception"].get("crossed"))
    require(
        not refs and len(doc["rows"]) == 790 and tests == 2766818, "Incomplete archive"
    )
    require(
        opportunities == 134449
        and counts
        == {
            "tests": 2610262,
            "selected": 692,
            "strict": 19,
            "repeated": 2,
            "crossed": 0,
        },
        "Key decisions",
    )
    print(
        f"Agreement bound checked on {tests:,} possible readouts. Verified all {selected:,} choices, original counts and crossed blocks."
    )
    print(
        f"Single edits, {opportunities:,} pilot exceptions among {counts['tests']:,} comparisons."
    )
    for r in data(OUT / "extra.csv"):
        x, y = (tuple(map(int, r[k].split("|"))) for k in ("wt", "alt"))
        require(
            sum(x) == sum(y) == int(r["n"]) and signed(x, y) == F(r["exception"]),
            "Extra draws",
        )


if __name__ == "__main__":
    verify()
