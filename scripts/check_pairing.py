"""Independently unpack recorded cells and verify the released pairing summaries."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
from math import comb, isclose
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "pairing" / "results"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(name, **filters):
    with (DIR / (name + ".csv")).open(newline="", encoding="ascii") as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == v for k, v in filters.items())
        ]


def close(a, b, eps=2e-9):
    if not isclose(float(a), float(b), rel_tol=0, abs_tol=eps):
        raise ValueError(f"{a} did not agree with {b}")


def measurements():
    # The provenance recount before removing reused reads has different row totals.
    with (ROOT / "support" / "provenance" / "recount.csv").open(encoding="ascii") as f:
        gaps = {
            r["window"]: {int(j) for j in r["no_raw_site"].split("|") if j}
            for r in csv.DictReader(f)
        }
    data = {}
    counts = Counter()
    with gzip.open(
        ROOT / "footprint_atlas" / "mouse.csv.gz", "rt", encoding="ascii"
    ) as f:
        for r in csv.DictReader(f):
            key = r["window"]
            positions = list(map(int, r["sites"].split("|")))
            n = int(r["rows"])
            call = bytes.fromhex(r["calls"])
            m = len(positions)
            require(len(call) == m * n and set(call) <= {0, 1, 2}, "Measured calls")
            cols = {p: call[i::m] for i, p in enumerate(positions)}
            require(key not in data and m == len(cols), "Nonunique input")
            no_data = {p for p, c in cols.items() if not any(c)}
            require(gaps[key] <= no_data, "Call recorded at missing target")
            data[key] = cols
            if key.startswith("W"):
                counts.update(
                    dict(
                        rows=n, sites=m, empty=len(no_data), pairs=comb(m, 2), regions=1
                    )
                )
    require(
        counts == dict(rows=18446, sites=8136, empty=21, pairs=379899, regions=100),
        "Unedited inventory",
    )
    return data, gaps


def checksizes():
    recorded = read("windows")
    require(len(recorded) == 880, "Eight views of 110 windows")
    for name in ("contrasts", "tree_checks"):
        for r in read(name):
            if name == "contrasts":
                selected = [
                    q
                    for q in recorded
                    if q["panel"] == r["panel"] and q["view"] == r["view"] and q["rate"]
                ]
                require(len(selected) == int(r["windows"]), "Missing fit")
                for k in ("pairs", "covered", "informative", "comparisons"):
                    require(
                        sum(int(q[k]) for q in selected) == int(r[k]), "Bad totals " + k
                    )
            else:
                selected = read("trees")
            a = [float(q[r["base"]]) for q in selected]
            b = [float(q[r["added"]]) for q in selected]
            close(mean(a), r["before"])
            close(mean(b), r["after"])
            close(mean(a) - mean(b), r["gain"])
            close(1 - mean(b) / mean(a), r["relative"])
            require(
                sum(x > y for x, y in zip(a, b, strict=True)) == int(r["better"]),
                "Window wins",
            )
            for chrom in ("chr8", "chr16"):
                close(
                    mean(
                        float(q[r["base"]]) - float(q[r["added"]])
                        for q in selected
                        if q["chrom"] == chrom
                    ),
                    r[chrom],
                )
    print("Recomputed all window contrasts and chromosome directions")


def count(data, r):
    v = data[r["window"]]
    a, b = v[int(r["left"])], v[int(r["right"])]
    h = Counter("x01"[i] + "x01"[j] for i, j in zip(a, b, strict=True))
    return h


def raw_stats(h):
    labels = ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx")
    a, b, c, d, u, v, w, x, y = [h[k] for k in labels]
    num, den = a * d, a * d + b * c
    recorded = num / den if den else None
    # Try all splits of fully missing rows, avoiding the analytic optimization.
    minvals = []
    maxvals = []
    for k in range(y + 1):
        opposite = (b + u + x + k) * (c + v + w + y - k)
        together = (a + u + w + k) * (d + v + x + y - k)
        if a * d + opposite:
            minvals.append(a * d / (a * d + opposite))
        if b * c + together:
            maxvals.append(together / (b * c + together))
    low = min(minvals, default=max(maxvals, default=None))
    high = max(maxvals, default=low)
    return a + b + c + d, den, recorded, low, high


def check_links(data, gap):
    rows = read("links")
    require(len(rows) == 1000, "Edited shortlist")
    keys = Counter()
    empty = set()
    for r in rows:
        table = count(data, r)
        require(int(r["total"]) == table.total(), "Molecule count")
        for k in ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx"):
            require(table[k] == int(r[k]), "Cell " + k)
        group = (r["window"], int(r["left"]), int(r["right"]))
        keys[group] += 1
        n, info, obs, lo, hi = raw_stats(table)
        if not n:
            require(
                any(z in gap[group[0]] for z in group[1:]), "Other reason for blank"
            )
            empty.add(group)
        for k, val in (
            ("called", n),
            ("informative", info),
            ("measured", obs),
            ("minimum", lo),
            ("maximum", hi),
        ):
            if val is None:
                require(r[k] == "", "Unsupported fraction")
            else:
                close(val, r[k])
        require((r["support"] == "1") == bool(info and n >= 20), "Unsupported score")
        if r["support"] == "1":
            for k in ("base", "full"):
                p = float(r[k])
                close(p**2 + obs * (1 - 2 * p), r[k + "_loss"])
    require(
        Counter(keys.values()) == {1: 354, 2: 323} and len(empty) == 5,
        "Overlap or raw gaps changed",
    )
    for k in ("blind", "coverage"):
        (line,) = read("link_scores", rule=k, top="5")
        group = defaultdict(list)
        for r in rows:
            if r["rule"] != k or r["support"] != "1":
                continue
            group[r["window"]].append(r)
        require(
            len(group) == 100 and sum(map(len, group.values())) == int(line["scored"]),
            "Support",
        )
        for prefix in ("robust", "span_robust", "sampling"):
            for win in ("base", "full"):
                require(
                    sum(v[prefix] == win for q in group.values() for v in q)
                    == int(line[prefix + "_" + win]),
                    "Winner counts",
                )
        for given, model in [("before", "base_loss"), ("after", "full_loss")]:
            close(
                mean(mean(float(y[model]) for y in z) for z in group.values()),
                line[given],
            )
    for r in read("middle_windows"):
        close(
            (float(r["base"]) + float(r["full"])) / 2 - float(r["gap_squared"]) / 4,
            r["midpoint"],
        )
    print(
        "Recounted 1,000 nominations from raw cell values, 677 distinct pairs, five unmeasured endpoints"
    )


def rotations(data):
    rows = read("rotations")
    require(
        len({(r["window"], r["start"]) for r in rows}) == len(rows) == 300,
        "Rotation grid",
    )
    for r in read("nearby"):
        tag = r["bases"]
        for k in ("near", "same"):
            require(
                sum(int(y[k + tag]) for y in rows) == int(r[k]), "Neighborhood counts"
            )
        close(
            mean(int(y["area" + tag]) / (2 * int(y["eligible"])) for y in rows),
            r["reference"],
        )
    for r in read("selection"):
        for time, column in (("base", "before"), ("alternative", "after")):
            if r[time] == "half":
                close(r[column], 0.25)
                continue
            vals = [
                float(t[r["scope"] + "_" + r[time]])
                for t in rows
                if r["plan"] == "rotated" or t["start"] == "0"
            ]
            close(mean(vals), r[column])
    for totals in read("repeat"):
        sets = read("selections", depth=totals["depth"])
        repeat = same = follow = half = 0
        original = retained = 0
        measured = defaultdict(list)
        for r in sets:
            n, den, y, *_ = raw_stats(count(data, r))
            require(n == int(r["joint"]), "Joint coverage")
            require(bool(den and n >= 20) == bool(int(r["support"])), "Scored flag")
            change = int(r["first_full"]) - int(r["first_base"])
            tags = ["next", "last"] if r["last_top"] else ["next"]
            other = [int(r[t + "_full"]) - int(r[t + "_base"]) for t in tags]
            repeat += sum(int(r[t + "_top"]) for t in tags)
            same += sum(change * z > 0 for z in other)
            follow += len(other)
            half += int(all(2 * z * change >= change * change for z in other))
            original += abs(change)
            retained += mean(other) * (1 if change > 0 else -1)
            if r["support"] == "1" and len(tags) == 2:
                p = [float(r[t + "_full"]) / 10**6 for t in ["first"] + tags]

                def loss(prob):
                    return prob**2 + (1 - 2 * prob) * y

                measured[r["window"]].append(
                    (loss(p[0]), mean([loss(t) for t in p[1:]]), loss(mean(p[1:])))
                )
        for key, value in zip(
            ("repeats", "same", "follow", "half_all"),
            (repeat, same, follow, half),
            strict=True,
        ):
            require(int(totals[key]) == value, "Nominations " + key)
        close(retained / original, totals["fraction"])
        for r in rows:
            if measured and r["start"] == "0":
                for stage, v in zip(
                    ("chosen", "single", "average"),
                    zip(*measured[r["window"]], strict=True),
                    strict=True,
                ):
                    close(r["top_" + stage + "_full"], mean(v))
    print(
        "Rebuilt selection error from calls, held-batch scores, overlap and orientation counts"
    )


def inference():
    for r in read("strains"):
        rows = read("groups", selection=r["selection"], condition=r["condition"])
        if r["library"] != "pooled":
            rows = [q for q in rows if q["library"] == r["library"]]
        require(
            len(rows) == int(r["groups"])
            and sum(int(y["allocations"]) == 1 for y in rows) == int(r["unique"]),
            "Unique assignments",
        )
        require(
            sum(int(y["b6"]) + int(y["cast"]) for y in rows) == int(r["fragments"]),
            "Fragments",
        )
        for k in ("information", "log_lr", "reverse_kl"):
            close(sum(float(q[k]) for q in rows), r[k], 1e-8)
        (exact,) = read(
            "proof",
            selection=r["selection"],
            condition=r["condition"],
            library=r["library"],
        )
        require(
            Fraction(1, 20)
            <= Fraction(int(exact["lower"]), int(exact["units"]))
            <= Fraction(int(exact["upper"]), int(exact["units"]))
            <= Fraction(r["decimal_upper"]),
            "Power outside ceiling",
        )
    for r in read("reverse", library="pooled"):

        def value(k):
            return Fraction(int(r[k]), int(r["units"]))

        require(
            min(value("null_low"), value("forecast_low")) > Fraction(1, 20),
            "A decision has changed",
        )
        require(value("power_high") < Fraction(4, 5), "Planning threshold reached")
        need = Fraction(157, 1000) if r["condition"] == "site" else Fraction(780, 1000)
        require(
            need - Fraction(1, 2000)
            < value("power_low")
            <= value("power_high")
            < need + Fraction(1, 2000),
            "Rounding",
        )
    print(
        "Verified pooled conditional counts, power enclosures and both decision thresholds"
    )


if __name__ == "__main__":
    checksizes()
    data, gaps = measurements()
    check_links(data, gaps)
    rotations(data)
    inference()
