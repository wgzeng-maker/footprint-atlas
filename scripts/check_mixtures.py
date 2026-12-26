"""Recompute held comparisons from counts without the fitting code or a solver."""

from collections import Counter, defaultdict
import csv
import hashlib
from math import fsum, log, sqrt
from statistics import fmean

from check_reporters import ROOT, check, near, read

STUDY = ROOT / "mixtures"
RESULTS = STUDY / "results"
TIMES = {
    "main": (1, 10, 30, 120, 480, 1440, 2880),
    "control": (120, 480, 1440),
    "three": (120, 480, 1440),
    "later": (120, 480, 2880),
    "dose": (4, 16, 64, 250, 1000, 4000),
}
RULES = ("middle", "edge", "flank", "gpc")


def key(r, names):
    return tuple(r[k] for k in names.split())


def rows(stem):
    return read(RESULTS / (stem + ".csv"))


def coded(r, col):
    for s in r[col].split("|"):
        k, v = s.split(".")
        check(int(v) > 0, "Positive counts")
        yield int(k, 16), int(v)


def adjacent(word):
    return (word & (word >> 1)).bit_count()


def samples():
    observed = {}
    for src in [ROOT / "activation/panel.csv", STUDY / "additional.csv"]:
        for r in read(src):
            n = int(r["sites"])
            if 5 <= n <= 8:
                s = r["series"]
                k = (
                    s,
                    f"b{r['background']}_{n}sites",
                    r.get("rep", r.get("name_rep")),
                    r["dose" if s == "dose" else "minute"],
                )
                values = (
                    int(r["molecules"]),
                    int(r["active"]),
                    list(map(int, r["patterns"].split("|"))),
                )
                check(observed.setdefault(k, values) == values, "Overlapping panel")
    check(
        len(observed) == 456 and sum(n for n, y, x in observed.values()) == 3404595,
        "Supplementary coverage",
    )
    effects = defaultdict(list)
    data = {}
    for r in read(STUDY / "availability.csv.gz"):
        idx = key(r, "series design name_rep level")
        n, y, f = observed.pop(idx)
        m = len(f).bit_length() - 1
        check(
            n == sum(f) == int(r["molecules"]) and 0 <= y <= n and len(f) == 1 << m,
            "Count reconciliation",
        )
        views = {v: Counter() for v in ("layout", "counts", *RULES)}
        data[idx] = n, y, views
        for word, c in coded(r, "histogram"):
            x = word & 255
            k = x.bit_count()
            views["layout"][x] += c
            views["counts"][k] += c
            for j, rule in enumerate(RULES, 1):
                block = (word >> (j * 8)) & 255
                check(
                    block < 1 << m and x < 1 << m and not block & x,
                    "Incompatible TF and nucleosome calls",
                )
                views[rule][x, block] += c
        check(views["layout"] == Counter(dict(enumerate(f))), "Layout frequencies")
        for rule in RULES:
            for subset in ("all", "two_bound"):
                if subset == "two_bound" and not (
                    idx[0] in ("main", "control") and m == 6 and idx[3] == "1440"
                ):
                    continue
                size = obs = uniform = free = 0
                for (x, mask), w in views[rule].items():
                    k = x.bit_count()
                    if subset != "all" and k != 2:
                        continue
                    allowed = (1 << m) - 1 - mask
                    a = allowed.bit_count()
                    size += w
                    obs += w * adjacent(x)
                    uniform += w * k * (k - 1) / m
                    # Each adjacent unmasked pair has this same inclusion probability.
                    if k >= 2:
                        free += w * adjacent(allowed) * k * (k - 1) / (a * (a - 1))
                effects[(*idx, rule, subset)] = obs / size, uniform / size, free / size
    check(not observed, "Unvisited samples")
    groups = defaultdict(list)
    for r in rows("available"):
        if r["subset"] not in ("all", "two_bound"):
            continue
        idx = key(r, "series design name_rep level rule subset")
        values = effects.pop(idx)
        for val, field in zip(
            values, ("observed", "uniform", "available"), strict=True
        ):
            near(r[field], val, field)
        if r["subset"] == "all":
            groups[key(r, "series level name_rep rule")].append(values)
    check(not effects, "Missing geometry summaries")
    for r in rows("available_means"):
        values = groups.pop(key(r, "series level name_rep rule"))
        check(len(values) == 12, "Design count")
        a, b, c = map(fmean, zip(*values, strict=True))
        near(a - c, r["remaining"], "Geometric remainder")
        if a - b >= 0.02:
            near((c - b) / (a - b), r["share"], "Reproduced excess")
        else:
            check(not r["share"], "Near-zero denominator")
    check(not groups, "Incomplete mask summary")
    return data


def differences(data):
    for path, sha in (
        (
            RESULTS / "selected.csv",
            "da00e2736a257a682882a0c169e2fbac33321f4702d15452886de084eeea4f11",
        ),
        (
            STUDY / "scores.csv.gz",
            "2ba2ccf6670e1a0efb58d0e8d82aa7e958093a49d49497dab0f93c7355900cd0",
        ),
        (
            RESULTS / "response_weights.csv",
            "415c6ed4bb00b35ace49b0adff92ad4526cd8ceb0c2a9ad186c7ddf1579ec8d4",
        ),
    ):
        check(
            hashlib.sha256(path.read_bytes()).hexdigest() == sha,
            "Changed frozen file " + path.name,
        )
    selected = {key(r, "design view"): [r[k] for k in "abc"] for r in rows("selected")}
    scores = {
        key(r, "design view middle"): list(map(float, r["score"].split("|")))
        for r in read(STUDY / "scores.csv.gz")
    }
    groups = defaultdict(list)
    names = "study train test view design mode estimate"
    for r in rows("gaps"):
        d, v = key(r, "design view")
        gap = float(r["first"]) - float(r["second"])
        noise = 1 / int(r["n_high"]) + 1 / int(r["n_other"])
        if r["estimate"] == "subtract":
            gap -= float(r["first_control"]) - float(r["second_control"])
            noise += 1 / int(r["n_control_high"]) + 1 / int(r["n_control_other"])
        near(gap, r["gap"], "Pairwise gap")
        lower = None
        if r["train"] == "1" and r["mode"] in ("calls", "dedup", "full"):
            if r["study"] == "time":
                score = scores[d, v, str(selected[d, v].index(r["high"]))]
                for k, fld in (("high", "first"), ("against", "second")):
                    n, _, dist = data["main", d, "2", r[k]]
                    near(
                        sum(q * score[i] for i, q in dist["layout"].items()) / n,
                        r[fld],
                        "Frozen time score",
                    )
            lower = gap - sqrt(log(138 / 0.05) * noise / 2)
            near(lower, r["iid_lower"], "Technical check")
        groups[key(r, names)].append((gap, lower))
    for r in rows("held"):
        tests = groups.pop(key(r, names))
        check(len(tests) == 6, "Three-way comparisons")
        near(min(t[0] for t in tests), r["minimum"], "Worst comparison")
        if r["train"] == "1" and r["mode"] in ("calls", "dedup", "full"):
            near(min(t[1] for t in tests), r["lower"], "Read-only lower bound")
    check(not groups, "Unreported comparisons")


def responses(data):
    weights = {}
    for r in rows("response_weights") + rows("response_reverse"):
        c = [float(r["c" + str(i)]) for i in range(len(TIMES[r["series"]]))]
        norm = sum(map(abs, c))
        check(norm <= 1.00000001, "Coefficient norm")
        weights[key(r, "design series view train")] = [w / max(1, norm) for w in c]
    check(len(weights) == 384, "All contrasts")
    groups = defaultdict(list)
    for r in rows("response_held"):
        d, s, v, i, j = key(r, "design series view train test")
        c = weights[d, "three" if s == "control" else s, v, i]
        target = noise = 0
        delta = Counter()
        for t, w in zip(TIMES[s], c, strict=True):
            n, y, h = data[s if s in ("dose", "control") else "main", d, j, str(t)]
            target += y * w / n
            noise += w * w / n
            for k, x in h[v].items():
                delta[k] += w * x / n
        largest = fsum(x for x in delta.values() if x > 0)
        residual = target - largest
        near(target, r["response_contrast"], "Promoter contrast")
        near(largest, r["largest_pattern_contrast"], "Best pattern contrast")
        near(residual, r["signed_lower"], "Transferred bound")
        near(noise, r["noise_sum"], "Independent-read noise")
        check(residual <= float(r["retrospective"]) + 1e-7, "Unattainable bound")
        groups[s, v, i, j].append((residual, noise))
    for r in rows("response_means"):
        group = groups.pop(key(r, "series view train test"))
        values, noise = zip(*group, strict=True)
        check(
            len(values) == 12 and sum(v > 1e-8 for v in values) == int(r["positive"]),
            "Responses",
        )
        avg = fmean(values)
        near(avg, r["held"], "Signed mean")
        if r["series"] == "main" and r["train"] == "1":
            near(
                avg - sqrt(2 * log(80) * sum(noise)) / 12,
                r["read_lower"],
                "Independent reads",
            )
            near(
                avg - fmean(sqrt(2 * log(960) * v) for v in noise),
                r["dependent_lower"],
                "Independent designs relaxed",
            )
    check(not groups, "Response grid")


def timing(data):
    payload = rows("guess")
    check(len(payload) == 2304, "Timing comparisons")
    for r in payload:
        s, d, i, v = key(r, "series design test view")
        n, a, first = data[s, d, i, r["early"]]
        m, b, second = data[s, d, i, r["late"]]
        x, z = first[v], second[v]
        # Optimal decision on a lookup table. A tie has half of its joint mass correct.
        best = sum(max(x[k] * m, z[k] * n) for k in x.keys() | z.keys()) / (2 * n * m)
        promoter = ((n - a) / n + b / m) / 2
        bound = promoter - best - sqrt(0.5 * log(4608 / 0.05) * (1 / n + 1 / m))
        near(best, r["pattern"], "Pattern accuracy")
        near(promoter, r["promoter"], "Label accuracy")
        near(bound, r["read_lower"], "Timing lower")
        near(promoter - best, r["advantage"], "Timing advantage")
        near(2 * (1 - best), r["shared"], "Shared probability")
        check(
            float(r["shared_lo"]) + 1e-7 >= 2 * (promoter - best),
            "Impossible minimum conditional effect",
        )


def raw_timing():
    links = read(STUDY / "time_libraries.csv")
    check(
        len(links) == 12 and sum(int(r["pairs"]) for r in links) == 5105160,
        "Raw time series",
    )
    samples = {r["run"]: key(r, "series minute rep") for r in links}
    calls = {}
    counts = {}
    for r in read(STUDY / "time_reads.csv.gz"):
        check(samples[r["run"]] == key(r, "series minute rep"), "Incorrect time link")
        s, m, i, b, k, t = key(r, "series method rep background sites minute")
        d = "b" + b + "_" + k + "sites"
        idx = s, i, m, d, t
        check(idx not in calls, "Repeated time point")
        h = list(map(int, r["core"].split("|")))
        a, c, j = map(int, key(r, "assigned converted joint"))
        check(a >= c >= sum(h) >= j > 0 and len(h) == 4, "Promoter support")
        calls[idx] = h
        out = {"both": defaultdict(Counter), "individual": defaultdict(Counter)}
        size = 0
        for word, qty in coded(r, "patterns"):
            bits, hits = divmod(word, 4)
            size += qty
            detailed = f"{bits:0{2 * int(k)}b}"
            simple = tuple(
                detailed[j : j + 2] == "11" for j in range(0, len(detailed), 2)
            )
            out["both"][simple][hits] += qty
            out["individual"][bits][hits] += qty
        check(size == j, "Edge support")
        counts[idx] = (a, c, j, out)
    check(len(calls) == 696, "Raw reporter panel")
    main = rows("time_core")
    edges = rows("time_edges")
    check(len(main) == 2088 and len(edges) == 1728, "Raw comparisons")

    def phase(r):
        s, i, m, d, t, u = key(r, "series rep method design early late")
        return [(s, i, m, name, v) for name in (d, d[:3] + "0sites") for v in (t, u)]

    for r in main:
        k = int(r["cut"])
        fracs = [sum(calls[x][k:]) / sum(calls[x]) for x in phase(r)]
        a, b, c, d = fracs
        near(b - a - d + c, r["adjusted"], "Zero-site control")
    for r in edges:
        k, v = int(r["cut"]), r["view"]
        (a, b, n, p), (c, d, m, q) = [counts[x] for x in phase(r)[:2]]

        def reduce_cells(table):
            return {
                x: (sum(h.values()), sum(z for bit, z in h.items() if bit >= k))
                for x, h in table.items()
            }

        p, q = map(reduce_cells, (p[v], q[v]))
        x, y = [sum(t[1] for t in cells.values()) for cells in (p, q)]
        shared = p.keys() & q.keys()
        mass = sum(min(p[h][0] / n, q[h][0] / m) for h in shared)
        gap = (y / m - x / n + mass - 1) / 2
        near(gap, r["advantage"], "Direct balance")
        near(mass, r["shared"], "Pattern overlap")
        within = sum(
            min(p[h][0] / n, q[h][0] / m) * (q[h][1] / q[h][0] - p[h][1] / p[h][0])
            for h in shared
        )
        near(within, r["within"], "Shared pattern shift")
        for left, right, fld in ((a, c, "assigned_lower"), (b, d, "converted_lower")):
            # Count every unobserved early row as high, and every late row as low.
            # Even assigning all missing patterns to disjoint cells cannot remove the shared counts.
            total = sum(min(p[h][0] * right, q[h][0] * left) for h in shared)
            lo = ((n - x) * right + y * left + total) / (2 * left * right) - 1
            near(lo, r[fld], "Missing rows")
    focal = [
        r for r in rows("time_decision") if r["cut"] == "2" and r["view"] == "both"
    ]
    for r in focal:

        def select(group):
            return [
                x
                for x in group
                if x["design"] == "b1_7sites"
                and x["series"] == r["series"]
                and x["cut"] == "2"
                and x.get("view", "both") == "both"
                and x["early"] == "120"
                and x["late"] == str(TIMES[r["series"]][-1])
            ]

        for group, field, col in [
            (main, "adjusted", "adjusted"),
            (edges, "advantage", "min_gap"),
            (edges, "converted_lower", "min_bound"),
        ]:
            g = select(group)
            check(len(g) == 4, "Missing focal comparison")
            near(min(float(z[field]) for z in g), r[col], "Selected contrast")
        check(r["core_pass"] == "1" and r["balance_pass"] == "0", "Raw timing decision")


def spatial():
    for fname in ("restricted", "restricted_means"):
        for r in rows(fname):
            a, b, c = (float(r[k]) for k in ("sites", "neighbors", "pairs"))
            near(a - b, r["neighbor_gain"], "Neighbors")
            near(b - c, r["pair_gain"], "All pairs")
    groups = {}
    for r in rows("probe_means"):
        for kind in ("loss", "auc"):
            a, b, c = (float(r[kind + "_" + k]) for k in ("sites", "neighbors", "gain"))
            near(a - b if kind == "loss" else b - a, c, "Spatial gain")
        groups[key(r, "target context mode test assay condition")] = r
    for r in rows("probe_decision"):
        settings = key(r, "target context mode test")
        base = groups[(*settings, "reporter", "absent")]
        contextual = groups[(*settings, "reporter", "local")]
        near(
            1 - float(contextual["loss_gain"]) / float(base["loss_gain"]),
            r["reduction"],
            "Context sensitivity",
        )
        near(base["auc_gain"], r["rank_gain"], "Expression rank")


if __name__ == "__main__":
    csv.field_size_limit(2_000_000)
    data = samples()
    differences(data)
    responses(data)
    timing(data)
    raw_timing()
    spatial()
    print(
        "Reporter mixtures, geometry, transferred bounds and raw timing checks verified."
    )
