"""Recount the study from the packed bits, independently of the array search."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
import csv
import gzip
import subprocess
import tempfile

from .tables import ROOT, HERE, read

MASK = (1 << 64) - 1
ALL = (1 << 192) - 1


def require(ok, msg):
    if not ok:
        raise ValueError("Recount failed. " + msg)


def rows(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as f:
        yield from csv.DictReader(f)


def decode():
    out = defaultdict(dict)
    for row in rows(ROOT / "variants/draws.csv.gz"):
        p = list(map(int, row["positions"].split("|")))
        packed = int.from_bytes(bytes.fromhex(row["calls"]), "little")
        width = len(p)
        bits = [(packed >> (i * width)) & ((1 << width) - 1) for i in range(192)]
        out[row["window"]][row["version"]] = {
            s: sum(((v >> k) & 1) << i for i, v in enumerate(bits))
            for k, s in enumerate(p)
        }
    return out


def geometry(w, tags, grid, cases):
    return (
        "\n".join(
            [
                f"{len(grid)} {len(tags)} {len(cases)}",
                *(" ".join(str(w[t][s] & MASK) for s in grid) for t in tags),
                *(f"{tags.index(c['first'])} {tags.index(c['second'])}" for c in cases),
            ]
        )
        + "\n"
    )


def recount_search(doc, raw):
    source = []
    refs = []
    for w in doc["windows"]:
        panel = raw[w["window"]]
        tags = ["WT"] + sorted(t for t in panel if t != "WT" and "+" not in t)
        bases = [int(t[1:-1]) for t in tags[1:]]
        eligible = sorted(p for p in panel["WT"] if min(abs(p - b) for b in bases) > 5)
        require(
            eligible == [r["site"] for r in w["positions"] if r["why"] == "retained"],
            "position mask",
        )
        cases = w["combinations"]
        require(
            {(r["first"], r["second"]) for r in cases}
            == {(a, b) for a, b in combinations(tags[1:], 2) if a[1:-1] != b[1:-1]},
            "edits",
        )
        source.append(geometry(panel, tags, eligible, cases))
        for c in cases:
            ref = []
            for family in (0, 1, 4):
                r = c["rules"][family]
                ids = [eligible.index(v) for v in r["sites"]]
                ref.extend(
                    [
                        r["eligible"],
                        r["tied"],
                        r.get("change", [0])[0],
                        *ids,
                        *([-1] * (3 - len(ids))),
                    ]
                )
            refs.append(tuple(ref))
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "verify"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-march=native",
                str(HERE / "recount.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        result = subprocess.run(
            [exe], input="".join(source), capture_output=True, text=True, check=True
        )
    require(
        [tuple(map(int, v.split())) for v in result.stdout.splitlines()] == refs,
        "pilot winners or ties",
    )
    print(
        f"All {len(refs):,} searches agree on site, pair and triple winners, scores, and ties.",
        flush=True,
    )


def at_least(columns, k):
    """Update one exact lower threshold at a time, with bits for molecules."""
    slots = [-1] + [0] * k
    for count, mask in enumerate(columns, 1):
        for j in range(min(count, k), 0, -1):
            slots[j] |= slots[j - 1] & mask
    return slots[-1]


def recount_spans(win, panel):
    """Try every integer start; discard missing targets and guarded bases directly."""
    cuts = set(v for base in win["singles"].values() for v in range(base - 5, base + 6))
    free = set(range(512, 1536)) - cuts
    sites = sorted(set(panel["WT"]) & free)
    for family, width, m in ((2, 15, 3), (3, 147, 10)):
        options = []
        cache = {}
        for i in range(512, 1536 - width + 1):
            if any(p not in free for p in range(i, i + width)):
                continue
            subset = tuple(p for p in sites if i <= p < i + width)
            if len(subset) < m:
                continue
            k = (len(subset) + 1) // 2
            if subset not in cache:
                cache[subset] = {
                    t: (at_least((bits[p] for p in subset), k) & MASK).bit_count()
                    for t, bits in panel.items()
                    if "+" not in t
                }
            options.append(((i, i + width - 1, k), subset, cache[subset]))
        for c in win["combinations"]:
            r = c["rules"][family]
            require(r["eligible"] == r["searched"] == len(options) > 0, "span count")
            values = [
                max(
                    0,
                    v["WT"] - v[c["first"]] - v[c["second"]],
                    v[c["first"]] + v[c["second"]] - v["WT"] - 64,
                )
                for _, _, v in options
            ]
            top = max(values)
            span, coords, _ = options[values.index(top)]
            require(
                r["tied"] == values.count(top)
                and r.get("change", [0])[0] == top
                and tuple(r["span"]) == span
                and tuple(r["sites"]) == coords,
                "span choice",
            )


def compatible(r, labels):
    """Sets of rows compatible with each cell. They may overlap if calls are missing."""
    grid = [labels[s] for s in r["sites"]]
    if r["span"]:
        k = r["span"][-1]
        return (
            at_least((a for a, b in grid), len(grid) - k + 1),
            at_least((b for a, b in grid), k),
        )
    if len(grid) == 1:
        return grid[0]
    if len(grid) == 2:
        return tuple(a & b for a in grid[0] for b in grid[1])
    words = [a & b & c for a in grid[0] for b in grid[1] for c in grid[2]]
    return tuple(words[i] | words[7 - i] for i in range(4))


def union(masks, indices):
    mask = 0
    for i in indices:
        mask |= masks[i]
    return mask


def assert_obs(row, r):
    n = int(row["rows"])
    full = (1 << n) - 1
    if "decoded" not in row:
        sites = list(map(int, row["sites"].split("|")))
        calls = bytes.fromhex(row["calls"])
        row["decoded"] = {
            p: tuple(
                sum((v != excluded) << i for i, v in enumerate(calls[j :: len(sites)]))
                for excluded in (2, 1)
            )
            for j, p in enumerate(sites)
        }
    pairs = row["decoded"]
    complete, blank = full, full
    for p in r["sites"]:
        a, b = pairs[p]
        complete &= a ^ b
        blank &= a & b
    ref = dict(n=n, complete=complete.bit_count(), blank=blank.bit_count())
    if r["event"]:
        masks = compatible(r, pairs)
        inside = union(masks, r["event"])
        outside = union(masks, set(range(len(masks))) - set(r["event"]))
        ref.update(
            inside=n - outside.bit_count(),
            outside=n - inside.bit_count(),
            unknown=(inside & outside).bit_count(),
        )
    require(r["coverage"] == ref, "measured coverage")


def table_at(masks, batch):
    return [((v >> (batch * 64)) & MASK).bit_count() for v in masks]


def assert_sim(case, panel, r, tails):
    order = ["WT", case["first"], case["second"]]
    if "double" in case:
        order.append(case["double"])
    bits = [compatible(r, panel[tag]) for tag in order]
    for batch in range(3):
        require(
            r["tables"][batch] == [table_at(v, batch) for v in bits[:3]],
            "prediction cells",
        )
        if batch and len(bits) == 4:
            require(
                r["double_tables"][batch - 1] == table_at(bits[3], batch),
                "double cells",
            )
    negatives = [
        i for i, (p, a, b) in enumerate(zip(*r["tables"][0], strict=True)) if p > a + b
    ]
    require(negatives == r["event"], "negative cells")
    if not negatives:
        require(r["status"] == "no warning" and "change" not in r, "inactive")
        return
    p, a, b = [union(cols, negatives) for cols in bits[:3]]
    block = [
        ((p >> i) & 65535).bit_count()
        - ((a >> i) & 65535).bit_count()
        - ((b >> i) & 65535).bit_count()
        for i in range(0, 192, 16)
    ]
    totals = [sum(block[i : i + 4]) for i in (0, 4, 8)]
    require(block[4:] == r["blocks"] and totals == r["change"], "blocks")
    zero = (p & (a ^ b)) | (ALL ^ (a | b | p))
    m = 128 - (zero >> 64).bit_count()
    require(m == r["m"], "nonzero count")
    tails[m, totals[1] + totals[2]].append(r)


def verify_tails(tails):
    """Convolve all allocations of the two endpoint laws independently."""
    from fractions import Fraction

    states = [[1]]
    for m in range(129):
        if m:
            old = states
            states = []
            for j in range(m + 1):
                if j == m:
                    z = old[-1]
                    states.append(
                        [
                            2 * a + b
                            for a, b in zip(z + [0] * 3, [0] * 3 + z, strict=True)
                        ]
                    )
                else:
                    z = old[j]
                    states.append(
                        [a + b for a, b in zip(z + [0, 0], [0, 0] + z, strict=True)]
                    )
        for (count, s), rows_to_check in tails.items():
            if count != m:
                continue
            bound = (
                Fraction(1)
                if s <= 0
                else max(Fraction(sum(v[: m - s + 1]), sum(v)) for v in states)
            )
            for r in rows_to_check:
                status = (
                    "weakened"
                    if min(r["change"]) < 4
                    else "passed"
                    if bound * 974500 <= 1
                    else "repeated"
                )
                require(
                    float(bound) == r["p"] and status == r["status"], "test decision"
                )


def review(doc, raw):
    measured = {r["window"]: r for r in rows(ROOT / "footprint_atlas/mouse.csv.gz")}
    tails = defaultdict(list)
    checked = 0
    for w in doc["windows"]:
        key = w["window"]
        recount_spans(w, raw[key])
        grid = {t: {s: (ALL ^ b, b) for s, b in x.items()} for t, x in raw[key].items()}
        for case in w["combinations"]:
            for rule in case["rules"]:
                assert_obs(measured[key], rule)
                assert_sim(case, grid, rule, tails)
                checked += 1
    require(checked == 48725, "five families per candidate")
    verify_tails(tails)
    print(
        f"All {checked:,} groups checked against predictions and measured original, including inactive cases."
    )


if __name__ == "__main__":
    report = read()
    raw = decode()
    recount_search(report, raw)
    review(report, raw)
