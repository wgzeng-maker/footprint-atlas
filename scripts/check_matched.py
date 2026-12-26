"""Rebuild the partial reporter results using plain strings and integer counters."""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import product
from math import exp, log
from check_reporters import ROOT, check, near, read

BASE = ROOT / "mixtures"
RES = BASE / "results"
LATE = {"main": "2880", "control": "1440"}
RULES = ("gapped", "relaxed")
VIEWS = ("count", "both", "individual")
DESIGN = "b1_7sites"


def decode(row):
    width = 2 * int(row["sites"]) + 3
    last = -1
    for cell in row["cells"].split("|"):
        x, w = cell.split(".")
        code, n = int(x, 16), int(w)
        check(last < code < 3**width and n > 0, "Malformed pattern")
        last = code
        chars = []
        for _ in range(width):
            code, i = divmod(code, 3)
            chars.append("01?"[i])
        yield "".join(reversed(chars)), n


def input_tables():
    """Recover both previous reporter histograms from ternary calls."""
    csv.field_size_limit(2**21)

    def key(r):
        return tuple(
            r[k]
            for k in "series minute rep run method background sites assigned converted".split()
        )

    prev = {key(r): r for r in read(BASE / "time_reads.csv.gz")}
    focal = {}
    for r in read(BASE / "partial.csv.gz"):
        earlier = prev.pop(key(r))
        counts = dict(decode(r))
        check(
            sum(counts.values()) == int(r["converted"]) <= int(r["assigned"]),
            "Conversion",
        )
        core = Counter()
        joint = Counter()
        for word, n in counts.items():
            y = word[-3:].count("0")
            if "?" not in word[-3:]:
                core[y] += n
            if "?" not in word:
                joint[4 * int("0" + word[:-3], 2) + y] += n
        check("|".join(str(core[i]) for i in range(4)) == earlier["core"], "Core")
        check(
            "|".join(f"{x:x}.{joint[x]}" for x in sorted(joint)) == earlier["patterns"],
            "Fully observed molecules",
        )
        if r["background"] == "1" and r["sites"] == "7":
            focal[r["series"], r["rep"], r["method"], r["minute"]] = counts
    check(len(prev) == 336 and len(focal) == 24, "Panel size")
    return focal


def flag(word, view):
    x, y = word[:-3], word[-3:]
    if view != "individual":
        pairs = [x[i : i + 2] for i in range(0, len(x), 2)]
        x = "".join("1" if p == "11" else "0" if "0" in p else "?" for p in pairs)
        if view == "count":
            x = "".join(sorted(x, key="1?0".index))
    return x, "1" if y.count("0") >= 2 else "0" if y.count("1") >= 2 else "?"


def project(group, view, complete=False):
    hist = Counter()
    for word, n in group.items():
        if not complete or "?" not in word:
            hist[flag(word, view)] += n
    return hist


def adverse(hist, side):
    ans = Counter()
    for (x, y), n in hist.items():
        ans[x, int(y) if y != "?" else int(side == "early")] += n
    return ans


def score(a, b):
    fixed = {x for x, y in a if "?" not in x} & {x for x, y in b if "?" not in x}
    counts = Counter()
    delta = Counter()
    for x, y, z in product(fixed, (0, 1), (0, 1)):
        pairs = a[x, y] * b[x, z]
        counts[x] += pairs
        delta[x] += pairs * (z - y)
    return delta, counts


@lru_cache(maxsize=16384)
def expand(x, view):
    if view == "count":
        return tuple(
            "1" * k + "0" * (len(x) - k)
            for k in range(x.count("1"), len(x) - x.count("0") + 1)
        )
    return tuple(map("".join, product(*["01" if c == "?" else c for c in x])))


def partition(data, view):
    # For each complete x, count how many reads must or could take that value.
    fixed = Counter()
    optional = Counter()
    groups = {}
    for (x, y), n in data.items():
        if "?" not in x:
            fixed[x, y] += n
        else:
            groups[expand(x, view), y] = n
            for j in expand(x, view):
                optional[j, y] += n
    return fixed, optional, groups


def certificate(left, right, k, drop):
    """At a proposed bound of k/10000, give each read one common assignment
    against all its known partners. Split charges for uncertain pairs.
    """

    def keep(x):
        return not drop or "0" in x

    def cost(y, z):
        return 10000 * (z - y) - k

    fixed = sum(
        n * right[0][x, z] * cost(y, z)
        for (x, y), n in left[0].items()
        if keep(x)
        for z in (0, 1)
    )

    def variable(a, b, first):
        total = [0] * 5
        for (labels, y), n in a[2].items():
            c0, c1 = (cost(y, 0), cost(y, 1)) if first else (cost(0, y), cost(1, y))
            options = []
            for x in labels:
                if keep(x):
                    base = 4 * (b[0][x, 0] * c0 + b[0][x, 1] * c1)
                    extra = b[1][x, 0] * min(c0, 0) + b[1][x, 1] * min(c1, 0)
                    options.append((base, extra))
                else:
                    options.append((0, 0))
            for i in range(5):
                total[i] += n * min(p + i * q for p, q in options)
        return total

    v = variable(left, right, True)
    w = variable(right, left, False)
    return 4 * fixed + max(v[h] + w[4 - h] for h in range(5))


def reversal(data, cells, rule, record):
    result = []
    for choice in ("first", "second"):
        filled = []
        for side, group in zip(("early", "late"), data, strict=True):
            instructions = cells[rule, side]
            check(
                instructions.keys() == {k for k in group if "?" in k[0]},
                "Coverage of witness",
            )
            out = Counter()
            for (x, y), n in group.items():
                label = x
                if "?" in x:
                    row = instructions[x, y]
                    label = row[choice]
                    check(
                        n == int(row["count"]) and label in expand(x, "individual"),
                        "Illegal completion",
                    )
                    if choice == "first":
                        check(label == x.replace("?", "0"), "First completion rule")
                out[label, y] += n
            filled.append(out)
        shifts, weights = score(*filled)
        result.append((sum(shifts.values()), sum(weights.values())))
    check(
        result[1] == (int(record["attained_net"]), int(record["attained_matches"])),
        "Adverse example",
    )
    check(result[0][0] > 0 > result[1][0], "Both signs attainable")
    print(
        "Control series, replicate 1,",
        rule,
        "and identical promoter calls",
        "or".join(f" {100 * a / b:+.3f} points " for a, b in result).strip(),
    )


def check_changes(groups):
    original = {
        name: dict(groups["main", "2", "relaxed", t])
        for name, t in [("early", "120"), ("late", "2880")]
    }
    before = {side: Counter() for side in original}
    after = {side: Counter() for side in original}
    changes = 0
    called = 0
    for r in read(RES / "promoter_flips.csv"):
        s, x, n, ch = r["side"], r["observed"], int(r["count"]), int(r["changed"])
        check(original[s].pop(x) == n and 0 <= ch <= n, "Count after changing calls")
        full = r["edges"] + r["core"]
        check(
            len(full) == 17
            and all(a == b or a == "?" for a, b in zip(x, full, strict=True))
            and set(full + r["after"]) <= set("01"),
            "Filling before changing calls",
        )
        called += n * (3 - x[-3:].count("?"))
        for j, (a, b) in enumerate(zip(r["core"], r["after"], strict=True)):
            if a != b:
                check(x[14 + j] == a, "Only change previously recorded marks")
                changes += ch
        key = r["edges"], int(r["core"].count("0") >= 2)
        before[s][key] += n
        after[s][key] += n - ch
        after[s][r["edges"], int(r["after"].count("0") >= 2)] += ch
    check(
        not any(original.values()) and (changes, called) == (15, 70718),
        "Witness coverage",
    )
    a, v = score(before["early"], before["late"])
    b, w = score(after["early"], after["late"])
    check(
        v == w and v.total() == 6451617 and (a.total(), b.total()) == (41235, -1980),
        "Wrong mark example",
    )
    print(
        f"{changes} promoter flips out of {called} verified. Matched excess {a.total()} to {b.total()}."
    )


def stability(raw):
    full = {
        (r["series"], r["design"], r["rep"], r["method"], r["view"]): r
        for r in raw
        if r["early"] == "120" and r["late"] == LATE[r["series"]]
    }
    stable = read(RES / "stability.csv")
    coverage = read(RES / "coverage.csv")
    compression = read(RES / "compression.csv")
    check(
        (len(stable), len(coverage), len(compression)) == (288, 4608, 192),
        "Sensitivity size",
    )
    for r in compression:
        k = r["series"], r["design"], r["rep"], r["method"]
        coarse = full[k + (r["coarse"],)]
        fine = full[k + (r["fine"],)]
        same = int(r["same"])
        extra = int(r["extra"])
        check(
            int(coarse["pairs"]) == same + extra and int(fine["pairs"]) == same,
            "Compressed matches",
        )
        near(r["retained"], same / (same + extra), "Fraction retained")
        near(r["all_effect"], coarse["effect"], "Coarse shift")
        near(r["fine_effect"], fine["effect"], "Fine shift")
        near(
            (same * float(r["fine_effect"]) + extra * float(r["extra_effect"] or 0))
            / (same + extra),
            coarse["effect"],
            "Mixture identity",
        )
    for r in stable:
        db = 2 * max(0, int(r["net_lower"])) ** 2 / int(r["scale_upper"])
        near(db, r["exponent"], "Conditional exponent")
        check(
            (db > log(2592 / 0.05)) == bool(int(r["conditional"]))
            and (db > 10 * log(2592 / 0.05)) == bool(int(r["tenth"])),
            "Conditional check",
        )
        check(
            int(r["flips_lower"])
            <= int(r["flips_example"])
            == int(r["ones"]) + 2 * int(r["twos"]),
            "Flip bounds",
        )
    print("Validated 192 coarsening comparisons and 288 sensitivity tables.")


def verify():
    groups = input_tables()
    example = {
        (r["pattern"], r["outcome"]): (int(r["early"]), int(r["late"]))
        for r in read(RES / "matched_example.csv")
    }
    instr = defaultdict(dict)
    for r in read(RES / "reversal.csv"):
        target = instr[r["method"], r["side"]]
        k = r["pattern"], int(r["outcome"])
        check(k not in target, "Two completions in one world")
        target[k] = r
    check(set(instr) == set(product(RULES, ("early", "late"))), "Examples")
    raw = read(RES / "matched.csv")
    check_changes(groups)
    stability(raw)
    cons = read(RES / "consistent.csv")
    check(len(raw) == 864 and len(cons) == 576, "Endpoint coverage")

    def key(r):
        return (r["series"], r["rep"], r["method"], r["view"])

    main = {
        key(r): r
        for r in raw
        if r["design"] == DESIGN
        and r["early"] == "120"
        and r["late"] == LATE[r["series"]]
    }
    low = {(key(r), int(r["exclude"])): r for r in cons if r["design"] == DESIGN}
    for params in product(LATE, ("1", "2"), RULES, VIEWS):
        s, i, method, view = params
        r = main[params]
        data = [groups[s, i, method, t] for t in ("120", LATE[s])]
        a, b = [project(d, view) for d in data]
        if params == ("main", "2", "gapped", "both"):
            check(
                {k: (a[k], b[k]) for k in a.keys() | b.keys()} == example,
                "Example export",
            )
        x, y = [adverse(project(d, view, True), "early") for d in data]
        diff, weights = score(x, y)
        unmarked = "1" * (14 if view == "individual" else 7)
        top = "1111110" if view == "count" else unmarked
        check(weights[top] == max(weights.values()), "Dominant pattern")
        check(int(r["pairs"]) == weights.total(), "Full pairs")
        near(diff.total() / weights.total(), r["effect"], "Matched shift")
        near(weights[top] / weights.total(), r["largest"], "Match concentration")
        near(
            (diff.total() - diff[top]) / (weights.total() - weights[top]),
            r["without"],
            "Omit largest",
        )
        partial = adverse(a, "early"), adverse(b, "late")
        _, counts = score(*partial)
        partitions = [partition(q, view) for q in partial]
        for drop in (0, 1):
            item = low[params, drop]
            check(
                int(item["fixed_pairs"]) == counts.total() - drop * counts[unmarked],
                "Required matches",
            )
            k = round(float(item["lower"]) * 10000)
            check(
                certificate(*partitions, k, drop) >= 0
                and certificate(*partitions, k + 1, drop) < 0,
                "Invalid integer lower bound",
            )
            near(
                int(item["attained_net"]) / int(item["attained_matches"]),
                item["attained"],
                "Demonstrated effect",
            )
            check(k <= 10000 * float(item["attained"]) + 1e-6, "Inconsistent witnesses")
            if not drop and s == "control" and i == "1" and view == "individual":
                reversal(partial, instr, method, item)

    for r in cons:
        if r["exclude"] == "0":
            ep = next(
                z
                for z in raw
                if key(z) == key(r)
                and r["design"] == z["design"]
                and z["early"] == "120"
                and z["late"] == LATE[z["series"]]
            )
            w, losses = int(r["guaranteed_wins"]), int(r["loss_ceiling"])
            n = max(int(ep["converted_early"]), int(ep["converted_late"]))
            vals = [
                (w * log(1 + u) + losses * log(1 - u)) / n
                for u in (1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4)
            ]
            v = max(vals) + log(sum(exp(x - max(vals)) for x in vals) / len(vals))
            near(v, r["log_e"], "Technical score")
            check(int(r["technical"]) == int(v > log(2592 / 0.05)), "Technical flag")

    summaries = read(RES / "consistent_summary.csv")
    check(len(summaries) == 12, "Summary grid")
    for row in summaries:
        rows = [
            r
            for r in cons
            if all(r[k] == row[k] for k in ("series", "view", "exclude"))
        ]
        focal = [r for r in rows if r["design"] == DESIGN]
        check((len(rows), len(focal)) == (48, 4), "Groups")
        for label, column in (
            ("lowest", "lower"),
            ("reachable", "attained"),
            ("adjusted", "adjusted_lower"),
        ):
            near(min(float(r[column]) for r in focal), row[label], label)
        positives = Counter(r["design"] for r in rows if r["decision"] == "positive")
        check(
            sum(t == 4 for t in positives.values()) == int(row["designs_positive"]),
            "Designs",
        )
        check(positives[DESIGN] == int(row["positive"]), "Positive replicates")
    print(
        "Matched reads verified. 360 partial histograms, 48 focal bounds and two sign reversals."
    )


if __name__ == "__main__":
    verify()
