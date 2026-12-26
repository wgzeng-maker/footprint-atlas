"""Check every locked direction, exact held likelihood and test denominator offline."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, isclose, log, prod, sqrt, exp, fsum
from check_resolution import read, need


def trial(x, y):
    """Enumerate the unknown 111 separately in each version and pair the supports."""

    def fixed(h):
        for joint in range(sum(h) + 1):
            shift = joint - h[7]
            cells = [
                k + shift if i in (1, 2, 4, 7) else k - shift for i, k in enumerate(h)
            ]
            if min(cells) >= 0:
                yield shift, factorial(sum(cells)) // prod(map(factorial, cells))

    a, b = dict(fixed(x)), dict(fixed(y))
    return {j: v * a[-j] for j, v in b.items() if -j in a}


def together(items):
    vals = {0: 1}
    for item in items:
        more = Counter()
        for a, b in product(item, vals):
            more[a + b] += item[a] * vals[b]
        vals = more
    return vals


def mass(f, threshold=None):
    if threshold is None:
        return Fraction(sum(n for j, n in f.items() if j >= 0), sum(f.values()))
    return Fraction(f[threshold], sum(f.values()))


def shifted(f, score, sign):
    high = max(log(v) + k * score for k, v in f.items())
    w = {k: exp(log(v) + k * score - high) for k, v in f.items()}
    return fsum(v for k, v in w.items() if k * sign >= 0) / fsum(w.values())


def grid():
    rows = read("human_grid")
    earlier = read_field()
    total = Counter()
    p = 0
    for row in rows:
        info = earlier[row["region"]]
        n = int(info["pilot_sites"])
        need(n == int(row["sites"]) and int(row["reads"]) == int(info["matched"]))
        total[row["region"]] += int(row["triples"])
        if row["band"] == "spaced":
            p += n
    need(len(total) == 236 and p == 119911 and sum(total.values()) == 5508814579)
    for name, k in total.items():
        n = int(earlier[name]["pilot_sites"])
        need(k == n * (n - 1) * (n - 2) // 6)
    return total


def read_field():
    import csv
    from check_resolution import ROOT

    with (ROOT / "field" / "results" / "regions.csv").open(encoding="ascii") as f:
        return {
            row["region"]: row for row in csv.DictReader(f) if row["status"] == "scored"
        }


def direction(x, y):
    def terms(h):
        odds = Fraction(
            prod(2 * h[i] + 1 for i in (1, 2, 4, 7)),
            prod(2 * h[i] + 1 for i in (0, 3, 5, 6)),
        )
        return odds, sum(Fraction(2, 2 * j + 1) for j in h)

    a, u = terms(x)
    b, v = terms(y)
    return (b > a) - (b < a), log(float(b / a)) / sqrt(float(u + v))


def main():
    earlier = grid()
    samples = {}
    summary = defaultdict(Counter)
    local = {(r["region"], r["band"], r["rule"]): r for r in read("human_local")}
    for r in read("human_choices"):
        name, b, rule = r["region"], r["band"], r["rule"]
        need(name in earlier)
        saved = local.pop((name, b, rule))

        def cells(key):
            return [
                tuple(int(v) for v in r[key + "_" + g].split("|"))
                for g in ("ref", "alt")
            ]

        x, y = cells("pilot")
        sign, score = direction(x, y)
        need(
            int(saved["direction"]) == sign
            and isclose(float(saved["score"]), score, abs_tol=5.1e-10)
        )
        raw = [trial(*cells(q)) for q in ("forward", "reverse")]
        need(len(together(raw)) == int(saved["possible"]))
        arms = [
            {sign * k: v for k, v in item.items()} if sign else {0: 1} for item in raw
        ]
        f = together(arms)
        best = mass(f, max(f))
        actual = mass(f)
        check = summary[b, rule]
        for tag, flag in (
            ("variable", len(together(raw)) > 1),
            ("nominal", 20 * best <= 1),
            ("attainable", 20 * 708 * best <= 1),
            ("passes", 20 * 708 * actual <= 1),
        ):
            need(int(saved[tag]) == flag)
            check[tag] += int(flag)
        need(isclose(float(saved["p"]), float(actual), rel_tol=1e-12))
        need(isclose(float(saved["minimum"]), float(best), rel_tol=1e-12))
        for label, w in zip(("all", "forward", "reverse"), (f, *arms), strict=True):
            samples[b, rule, label, name] = w
    need(not local and len(samples) == 3 * 1416)
    for row in read("human_summary"):
        b, rule, side = row["band"], row["rule"], row["orientation"]
        if side == "all":
            need(all(int(row[k]) == v for k, v in summary[b, rule].items()))
        joint = together(samples[b, rule, side, name] for name in earlier)
        need(isclose(float(row["p"]), float(mass(joint)), rel_tol=1e-12))
        need(
            isclose(
                float(row["aligned_excess"]),
                -sum(k * v for k, v in joint.items()) / sum(joint.values()),
                abs_tol=1e-9,
            )
        )
        for field, sign in (("log_lower", 1), ("log_upper", -1)):
            theta = float(row[field])
            if abs(theta) == float("inf"):
                need(min(k * sign for k in joint) == 0)
            else:
                need(isclose(shifted(joint, theta, sign), 0.025, abs_tol=1e-8))
    print(
        "Verified the 236 region inventories, 1,416 pilot directions and exact held tests, including 18 combined laws and intervals."
    )


if __name__ == "__main__":
    main()
