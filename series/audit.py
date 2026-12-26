"""Cross-check counts and predictions from different source tables and equations."""

from fractions import Fraction as F
from itertools import combinations
from math import exp, log, sqrt
from statistics import mean

from footprint_atlas.thresholds import bounds
from patches.tables import data, require
from swaps.audit import cells
from .study import OUT, SOURCE, SAMPLES, reconstruct


def from_all_pairs(sample, minute="480", view="gapped"):
    """Access the larger reporter matrices independently of eight_hours.csv."""
    result = {}
    slots = {
        (int(r["left"]), int(r["right"])): int(r["sites"])
        for r in data(SOURCE.parent / "layout.csv")
    }
    require(len(slots) == 9, "Incomplete block layout")
    for row in data(SOURCE.parent / f"{sample[:-1]}-{sample[-1]}-{minute}.csv.gz"):
        if row["view"] != view:
            continue
        require(
            row["series"] + row["rep"] == sample and row["minute"] == minute,
            "Library mismatch",
        )
        for pair, h in cells(row):
            if pair in slots:
                key = "B" + row["background"], slots[pair], sample, int(row["sites"])
                require(key not in result, "Repeated table")
                result[key] = tuple(h[i] for i in (0, 1, 3, 4, 2, 5, 6, 7, 8))
    require(len(result) == 180, "Missing pair tables")
    return result


def invert(x, y, ratios):
    """Solve z(1−x−y+z) = OR(x−z)(y−z) via a quadratic root."""
    t = exp(mean(map(log, ratios)))
    b = 1 + (t - 1) * (x + y)
    r = sqrt(b * b - 4 * (t - 1) * t * x * y)
    return 2 * t * x * y / (b + r) if b >= 0 else (b - r) / (2 * (t - 1))


def run():
    source = {}
    for s in SAMPLES:
        source.update(from_all_pairs(s))
    require(
        source
        == {
            (*key, k): h
            for key, versions in reconstruct().items()
            for k, h in enumerate(versions)
        },
        "Table order or layout",
    )
    checks = 0
    for r in data(OUT / "panels.csv"):
        key = r["background"], int(r["block"]), r["sample"]
        errors = [
            abs(bounds(source[(*key, i)][:4], source[(*key, j)][:4]).forced)
            for i, j in combinations(range(10), 2)
        ]
        require(
            abs(max(errors) / 2 - F(r["complete_pairs"])) <= F(1, 10**12),
            "Pair fit disagrees with two-table formula",
        )
        checks += len(errors)
    losses = {}
    for r in data(OUT / "hidden.csv.gz"):
        bg, j, s, k = r["background"], int(r["block"]), r["sample"], int(r["version"])
        require((j == k) == (r["where"] == "changed"), "Wrong comparison")
        other = next(t for t in SAMPLES if t[:-1] == s[:-1] and t != s)
        require(r["training"] == other, "Wrong training library")
        a, b, c, d = source[bg, j, s, k][:4]
        n = a + b + c + d
        require(n == int(r["reads"]), "Wrong read count")
        x, y, q = (c + d) / n, (b + d) / n, d / n
        require(abs(float(r["observed"]) - q) < 1e-12, "Wrong target")
        ratios = []
        for i in range(10):
            a, b, c, d = source[bg, j, other, i][:4]
            ratios.append((a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5)))
        train = ratios[:k] + ratios[k + 1 :]
        same = (
            ratios[j:k] + ratios[k + 1 :] if k >= j else ratios[:k] + ratios[k + 1 : j]
        )
        require(len(same) == int(r["same_state"]), "Bad motif partition")
        points = dict(
            prior_odds=invert(x, y, [ratios[k - 1]]),
            mean_odds=invert(x, y, train),
            motif_odds=invert(x, y, same or train),
            same_dna=invert(x, y, [ratios[k]]),
            independent=x * y,
        )
        for method, p in points.items():
            require(abs(p - float(r[method])) < 1e-11, "Wrong odds forecast")
        for method in ("free", "previous", "previous_pad", "pairs", "shared"):
            lo, hi = float(r[method + "_lo"]), float(r[method + "_hi"])
            points[method] = (lo + hi) / 2
            require(
                (lo - 1e-12 <= q <= hi + 1e-12) == bool(int(r[method + "_hit"])),
                "Range inclusion",
            )
        for method, p in points.items():
            for label in (s, "all"):
                losses.setdefault((r["where"], label, method), []).append(
                    100 * abs(p - q)
                )
    for r in data(OUT / "scores.csv"):
        v = losses.pop((r["where"], r["sample"], r["method"]))
        require(
            len(v) == int(r["n"]) and abs(mean(v) - float(r["mae_pp"])) < 5.01e-7,
            "Wrong score",
        )
    require(not losses, "Unreported scores")
    print(
        f"Checked {len(source)} independent table decodings, {checks} two-version bounds and every forecast error."
    )


if __name__ == "__main__":
    run()
