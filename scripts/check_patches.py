"""Independent arithmetic checks on aggregate human tables without optional packages."""

from collections import Counter
from fractions import Fraction
from math import comb, isclose, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from patches.tables import ORDER, OUT, data, unpack, require  # noqa:E402


def close(value, claimed):
    require(
        isclose(float(value), float(claimed), abs_tol=1e-12, rel_tol=1e-9),
        "Published value differs",
    )


def column_limit(block):
    # At t YES rows, there are at most min(t,c) successes in any one
    # column of count c. Find the endpoint by direct feasibility.
    n = block.n

    def endpoint(c, k):
        low, high = 0, n + 1
        while high - low > 1:
            t = (low + high) // 2
            if sum(min(t, x) for x in c) >= t * k:
                low = t
            else:
                high = t
        return low

    return n - endpoint(
        [n - x.lo for x in block.sites], len(block.sites) - block.k + 1
    ), endpoint([x.hi for x in block.sites], block.k)


def without_rows(t, blocks):
    parts = [column_limit(q) for q in blocks]
    if parts:
        lo = max(0, sum(v[0] for v in parts) - (len(parts) - 1) * t.n)
        hi = min(v[1] for v in parts)
        require(lo <= t.lo <= t.hi <= hi, "Impossible count at these site totals")
        return Fraction(lo, t.n), Fraction(hi, t.n)


def tail(g):
    # Draw the second version's molecules from the pooled positives
    # and negatives, independently within the two orientations.
    def terms(a, b):
        n = a[1] + b[1]
        pos = a[0] + b[0]
        return {
            k - b[0]: Fraction(comb(pos, k) * comb(n - pos, b[1] - k), comb(n, b[1]))
            for k in range(max(0, pos - a[1]), min(pos, b[1]) + 1)
        }

    left, right = (terms(*row) for row in g)
    return sum(x * y for i, x in left.items() for j, y in right.items() if i + j >= 0)


def score(source, row):
    sign = int(row["sign"])
    records = [unpack(source[k]) for k in ORDER[2:]]
    if sign < 0:
        records = [records[j] for j in (1, 0, 3, 2)]
    labels = [t for t, _ in records]
    require(
        sum(q.n for q in labels) == int(row["n"])
        and sum(q.hi - q.lo for q in labels) == int(row["unknown"]),
        "Denominator changed",
    )
    for i, m in enumerate(("lo", "hi")):
        x = [(q.lo, q.hi)[(u % 2) == i] for u, q in enumerate(labels)]
        d = [
            ((-1) ** (j + 1)) * Fraction(k, q.n) * abs(sign)
            for j, (k, q) in enumerate(zip(x, labels))
        ]
        close(sum(d) / 2, row[m])
        close(sum(d[:2]), row["forward_" + m])
        close(sum(d[2:]), row["reverse_" + m])
        if "worst_p" in row:
            pairs = [(k, q.n) for k, q in zip(x, labels)]
            p = tail([pairs[:2], pairs[2:]]) if sign else Fraction(1)
            close(p, row["best_p" if i else "worst_p"])
            if not i:
                close(min(1, p * 1652), row["adjusted"])
                flag = p * 1652 <= Fraction(1, 20) and min(sum(d[:2]), sum(d[2:])) > 0
                require(int(row["flag"]) == flag, "Family cutoff")
    bounds = [without_rows(*pair) for pair in records]
    if bounds[0]:
        for i, k in enumerate(("site_low", "site_high")):
            values = [q[(j % 2) == i] * ((-1) ** (j + 1)) for j, q in enumerate(bounds)]
            close(sum(values) * abs(sign) / 2, row[k])
            require(
                float(row["site_low"]) - 1e-10
                <= float(row["shuffle_low"])
                <= float(row["shuffle_high"]) + 1e-10
                <= float(row["site_high"]) + 2e-10,
                "Shuffle reference infeasible",
            )


def inputs():
    f = data(OUT / "nominations.csv.gz")
    old = {
        r["region"]: r
        for r in data(ROOT / "field/results/nominated.csv")
        if r["question"] == "site"
    }
    early = {}
    found = Counter()
    for r, q in zip(f, data(OUT / "field.csv"), strict=True):
        require(
            all(
                r[j] == q[j]
                for j in ("region", "family", "rule", "left", "right", "sites")
            ),
            "Mismatched case",
        )
        score(r, q)
        if int(q["flag"]):
            found[q["region"], q["family"]] += 1
        if q["family"] == "site":
            prev = old.pop(q["region"])
            require(
                prev["signal"] == r["signal"] and prev["left"] == r["left"],
                "Earlier selection",
            )
            for j, name in enumerate(
                ("forward_wt", "forward_alt", "reverse_wt", "reverse_alt")
            ):
                no, yes, c, d = map(int, prev[name].split("|"))
                t = unpack(r[ORDER[j + 2]])[0]
                require((no, yes, c, d) == (t.n - t.hi, t.lo, 0, 0), "Earlier counts")
        if q["family"] == "short":
            early[q["region"]] = r
    require(not old and len(early) == 236 and len(f) == 1652, "Incomplete check")
    expected = {
        (k, t) for k in ("7-14", "14-08", "14-11") for t in ("site", "pair")
    } | {("14-11", "short")}
    require(found == Counter(expected), "Unexpected flagged case")
    for r, q in zip(
        data(OUT / "profiles.csv.gz"), data(OUT / "forecast.csv"), strict=True
    ):
        require(
            all(
                r[j] == q[j]
                for j in ("region", "target", "rank", "family", "rule", "left", "right")
            )
            and r["direction"] == q["sign"]
            and r["score"] == q["forecast"],
            "Mismatched model case",
        )
        if r["target"] == "selected":
            require(
                float(r["score"]) * int(q["sign"]) > 0, "Rounded away the direction"
            )
        score(r, q)
        if (
            r["family"] == "short"
            and r["rank"] == "independent"
            and r["target"] == "selected"
        ):
            early[r["region"]] = r
    return early


def joint(selection):
    results = {(r["region"], r["control"]): r for r in data(OUT / "residuals.csv")}
    n = disagree = omitted = 0
    checks = data(OUT / "within.csv.gz")
    tol = Fraction(1, 20 * 638)
    for i in range(0, len(checks), 2):
        region = checks[i]["region"]
        q = selection.pop(region)
        for side, row in enumerate(checks[i : i + 2]):
            require(
                (row["region"], row["orientation"], row["left"], row["right"])
                == (region, ("forward", "reverse")[side], q["left"], q["right"]),
                "Frozen label",
            )
            for j, label in enumerate(("ref", "alt")):
                counts = tuple(map(int, row[label].split(":")))
                t = unpack(q[ORDER[2 + side * 2 + j]])[0]
                u = int(row[label + "_total"]) - sum(counts)
                n += sum(counts)
                disagree += counts[1] + counts[2]
                omitted += u
                require(
                    t.n == sum(counts) + u
                    and min(u, *counts) >= 0
                    and t.lo - u <= counts[1] + counts[3] <= t.hi,
                    "Molecule totals",
                )
        for name in ("anchor", "sites"):
            prob = []
            offset = 0
            for row in checks[i : i + 2]:
                low, *coeff = map(int, row[name].split(":"))
                offset += low
                require(
                    coeff[-low] > 0 and min(coeff) >= 0, "Observed answer impossible"
                )
                prob.append([Fraction(x, sum(coeff)) for x in coeff])
            best = prod(p[-1] for p in prob)
            r = results.pop((region, name))
            close(best, r["best"])
            require(int(r["attainable"]) == int(best <= tol), "Attainability")
            amounts = Counter()
            for j, x in enumerate(prob[0]):
                for k, y in enumerate(prob[1]):
                    amounts[offset + j + k] += x * y
            close(sum(v for u, v in amounts.items() if u >= 0), r["complete_p"])
            close(-sum(u * v for u, v in amounts.items()), r["excess"])
            require(
                sum(value > 0 for value in amounts.values()) == int(r["possible"]),
                "Support size",
            )
    require(
        not selection
        and not results
        and (n + omitted, omitted, disagree) == (30985, 123, 3642),
        "Panel sizes",
    )


if __name__ == "__main__":
    joint(inputs())
    print(
        "Checked 1,652 early nominations, 830 profile and comparison choices and 30,985 follow-up molecules."
    )
