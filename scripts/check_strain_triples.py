"""Recount version comparisons by changing triple and quadruple margins directly."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import product
from math import factorial, isclose, log, prod

from check_transfer import ROOT, need, source, VERSIONS

OUTPUT = ROOT / "triples" / "results"


def read(stem):
    with (OUTPUT / (stem + ".csv")).open(newline="", encoding="ascii") as f:
        return list(csv.DictReader(f))


def marginal(row, k):
    d = Counter()
    for j, n in enumerate(row):
        word = f"{j:04b}"
        d[int(word[:k] + word[k + 1 :], 2)] += n
    return [d[k] for k in range(8)]


def span(cells):
    odds = [v for w, v in enumerate(cells) if w.bit_count() % 2]
    evens = [v for w, v in enumerate(cells) if not w.bit_count() % 2]
    return range(-min(odds), min(evens) + 1)


def choice(weights):
    scores = []
    for k in range(4):
        p, q = [marginal(z, k) for z in weights]
        ratio = prod(
            x / y if i.bit_count() % 2 else y / x
            for i, (x, y) in enumerate(zip(p, q, strict=True))
        )
        scores.append(max(ratio, 1 / ratio))
    return scores.index(max(scores))


def feasible(h, triple_fixed):
    """Differences of full histograms are determined by four 111 shifts and one 1111 shift."""
    runs = [(0,) if triple_fixed else span(marginal(h, k)) for k in range(4)]
    for shifts in product(*runs):
        base = [
            sum(a for a, c in zip(shifts, f"{i:04b}", strict=True) if c == "0")
            for i in range(16)
        ]
        low = max(base[i] - h[i] for i in range(16) if i.bit_count() % 2 == 0)
        high = min(base[i] + h[i] for i in range(16) if i.bit_count() % 2)
        for s in range(low, high + 1):
            out = tuple((s - k) * (-1) ** i.bit_count() for i, k in enumerate(base))
            need(
                sum(out) == 0 and all(x + n >= 0 for x, n in zip(out, h, strict=True)),
                "Invalid alternative",
            )
            yield out


def number(terms):
    return sum(
        all(sum(col) == 0 for col in zip(*v, strict=True)) for v in product(*terms)
    )


def projected(rows, j):
    return sum(sum(v) == 0 for v in product(*(span(marginal(r, j)) for r in rows)))


def score(hist, fiber, p):
    """Ratio to the observed table, retaining rational probabilities until the logarithm."""
    a = b = 0
    for z in fiber:
        factor = prod(x**i for x, i in zip(p, z, strict=True))
        weight = Fraction(
            1, prod(factorial(x + i) for x, i in zip(hist, z, strict=True))
        )
        a += weight
        b += weight * factor
    return log(float(a / b))


def main():
    positions = defaultdict(list)
    for row in source("sites"):
        positions[row["locus"]].append(row["core"] == "1")
    weights = {}
    for row in source("pilot"):
        p = [Fraction(row[f"p{i:04b}"]) for i in range(16)]
        weights[row["locus"], row["version"]] = tuple(x / sum(p) for x in p)
    samples = defaultdict(Counter)
    for r in source("fragments"):
        lib, k, v = r["library"], r["locus"], r["version"]
        h = "".join(s for s, use in zip(r["calls"], positions[k], strict=True) if use)
        if not set(h) <= set("oP"):
            continue
        w = int(h.replace("o", "0").replace("P", "1"), 2)
        if lib in ("CI", "CII"):
            samples["primary", lib, k, v][w] += 1
            if r["tight"] == "1":
                samples["strict", lib, k, v][w] += 1
        else:
            samples["additional", lib, k, v][w] += 1
    records = read("strain_groups")
    index = {
        (r["selection"], r["task"], r["library"], r["locus"], r["version"]): r
        for r in records
    }
    need(len(index) == len(records), "Duplicate result")
    for k in positions:
        model = [weights[k, v] for v in VERSIONS]
        mix = [a + b for a, b in zip(*model, strict=True)]
        chosen = choice(model)
        for rule in ("primary", "strict", "additional"):
            full = []

            def verify(task, lib, n, tag="both", omit=None, lr=None):
                r = index.pop((rule, task, lib, k, tag))
                need(int(r["configurations"]) == n and n > 0, "Configuration total")
                need(r["omit"] == ("" if omit is None else str(omit + 1)), "Projection")
                if lr is not None:
                    need(
                        isclose(lr, float(r["log_lr"]), abs_tol=2e-9),
                        "Conditional likelihood ratio",
                    )
                if n == 1:
                    need(
                        float(r["log_lr"]) == 0 and r["varying"] == "0",
                        "Single configuration gave information",
                    )

            for lib in ("CIII", "CIV") if rule == "additional" else ("CII", "CI"):
                h = []
                for i, v in enumerate(VERSIONS):
                    hist = tuple(samples[rule, lib, k, v][word] for word in range(16))
                    h.append(hist)
                    f = list(feasible(hist, False))
                    t = list(feasible(hist, True))
                    for task, p in (
                        ("pattern", model[i]),
                        ("other", model[1 - i]),
                        ("shared", mix),
                    ):
                        verify(task, lib, len(f), v, lr=score(hist, f, p))
                    verify("fourth", lib, len(t), v, lr=score(hist, t, model[i]))
                full.extend(h)
                for task, fixed in (("contrast", False), ("contrast_fourth", True)):
                    verify(task, lib, number([feasible(x, fixed) for x in h]))
                for j in range(4):
                    verify("omit" + str(j + 1), lib, projected(h, j), omit=j)
                verify("chosen", lib, projected(h, chosen), omit=chosen)
            if rule != "additional":
                verify("borrow", "common", number([feasible(x, False) for x in full]))
                verify("borrow_chosen", "common", projected(full, chosen), omit=chosen)
    need(not index, "Unverified groups")
    for r in read("strain_tests"):
        rows = [
            t
            for t in records
            if (t["selection"], t["task"]) == (r["selection"], r["task"])
            and (r["library"] == "pooled" or t["library"] == r["library"])
        ]
        need(len(rows) == int(r["groups"]), "Missing groups")
        need(
            sum(int(t["configurations"]) > 1 for t in rows) == int(r["tables_vary"]),
            "Variable groups",
        )
        need(
            isclose(
                sum(float(t["log_lr"]) for t in rows), float(r["log_lr"]), abs_tol=1e-8
            ),
            "Pooled likelihood",
        )
        need(
            r["exact"] == "1"
            and r["numeric_low"] == r["numeric_high"]
            and float(r["numeric_low"]) <= float(r["decimal_upper"]),
            "Power check",
        )
    print(
        f"Rebuilt {len(records):,} conditional counts and checked strain forecasts by exact subset inversion."
    )


if __name__ == "__main__":
    main()
