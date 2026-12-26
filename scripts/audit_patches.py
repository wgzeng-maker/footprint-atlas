"""Raw cache audit using sliding arrays, matching and polynomial evaluation."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from fractions import Fraction
from math import isclose
import numpy as np

from check_order_panel import by_matching
from patches.gather import sources
from patches.tables import OUT, data, unpack, require, ORDER
from resolution.gather import inputs


def ranges(size):
    blocks = [np.arange(v, u - size + 2) for v, u in [(-512, -33), (33, 511)]]
    return np.concatenate(blocks)


def slide(values, width, axis=-1):
    return np.lib.stride_tricks.sliding_window_view(values, width, axis=axis).sum(-1)


def placements(pos, x):
    """Sum over bases with an explicit eligibility channel, independent of searchsorted."""
    mat = np.zeros((len(x) + 1, 1024), dtype=np.int16)
    mat[0, pos + 512] = 1
    mat[1:, pos + 512] = x
    for name, width, min_sites in (
        ("short", 15, 3),
        ("long", 147, 10),
        ("flanked", 15, 3),
    ):
        counts = slide(mat, width)
        extent = 45 if name == "flanked" else width
        index = ranges(extent)
        centers = index + 512 + (15 if name == "flanked" else 0)
        sites = counts[0]
        valid = sites[centers] >= min_sites
        event = 2 * counts[1:, centers] >= sites[centers]
        if name == "flanked":
            for col in (centers - 15, centers + 15):
                valid &= sites[col] >= min_sites
                event &= 2 * counts[1:, col] <= sites[col]
        diff = event[16:].sum(0) - event[:16].sum(0)
        yield name, extent, index[valid], diff[valid]


def tally(x):
    """Form position bit sets, retaining order of every pilot molecule."""
    return [int("".join(str(v) for v in col), 2) for col in x.T.tolist()]


def pair_check(a, b):
    first, second = tally(a), tally(b)
    site = [j.bit_count() - i.bit_count() for i, j in zip(first, second, strict=True)]
    best = max(map(abs, site))
    ix = next(i for i, v in enumerate(site) if abs(v) == best)
    chosen = site[ix], ix, ix, 1
    yield "site", *chosen, sum(abs(x) == best for x in site)
    ties = sum(abs(x) == best for x in site)
    for threshold in (2, 1):
        for i, j in combinations(range(len(site)), 2):
            count = (second[i] & second[j]).bit_count() - (
                first[i] & first[j]
            ).bit_count()
            if threshold == 1:
                count = site[i] + site[j] - count
            if abs(count) > best:
                ties, best, chosen = 1, abs(count), (count, i, j, threshold)
            elif abs(count) == best:
                ties += 1
    yield "pair", *chosen, ties


def pair_rows(pos, a, b, rows):
    for name, value, i, j, k, ties in pair_check(a, b):
        r = rows[name]
        require(
            (value, ties, int(pos[i]), int(pos[j]), f"{k}/{1 if i == j else 2}P")
            == (
                int(r["signal"]),
                int(r["tied"]),
                int(r["left"]),
                int(r["right"]),
                r["rule"],
            ),
            "Bitset search",
        )
    tot = np.arange(1, len(pos) + 1)
    v = (b.sum(1)[:, None] >= tot).sum(0) - (a.sum(1)[:, None] >= tot).sum(0)
    top = int(abs(v).argmax())
    require(
        rows["count"]["rule"] == f"{top + 1}/{len(pos)}P"
        and v[top] == int(rows["count"]["signal"])
        and int((abs(v) == abs(v[top])).sum()) == int(rows["count"]["tied"]),
        "Count scan",
    )
    for name, size, index, scores in placements(pos, np.vstack([a, b])):
        q = rows[name]
        chosen = abs(scores).argmax()
        require(
            int(q["left"]) == index[chosen]
            and int(q["right"]) == index[chosen] + size - 1
            and int(q["signal"]) == scores[chosen]
            and int(q["grid"]) == len(scores)
            and int(q["tied"]) == int((abs(scores) == abs(scores[chosen])).sum()),
            "Slide scan",
        )
    pos_signal, masks = by_matching(tally(a.T), tally(b.T))
    neg_signal, other = by_matching(tally(b.T), tally(a.T))
    if neg_signal > pos_signal:
        pos_signal, masks = -neg_signal, other
    require(int(rows["full"]["signal"]) == pos_signal, "Full rule by matching")
    return masks


def check_observed(row, pos, sets, masks=()):
    for label, values in sets.items():
        event, parts = unpack(row[label])
        flags = []
        if row["family"] == "full":
            for x in (values == 1, values != 0):
                flags.append(
                    sum(
                        any(w & m == m for m in masks)
                        for w in tally(x.T.astype(np.int8))
                    )
                )
        else:
            if row["family"] == "count":
                groups = [values]
            else:
                left, right = int(row["left"]), int(row["right"])
                if row["family"] == "pair":
                    groups = [values[:, (pos == left) | (pos == right)]]
                elif row["family"] == "flanked":
                    groups = [
                        values[:, (pos >= a) & (pos < a + 15)]
                        for a in (left, left + 15, left + 30)
                    ]
                else:
                    groups = [values[:, (pos >= left) & (pos <= right)]]
            yes, no = [], []
            names = []
            for j, (x, block) in enumerate(zip(groups, parts, strict=True)):
                target = int(len(parts) == 1 or j == 1)
                k = block.k
                if row["family"] not in ("pair", "count"):
                    require(k == (x.shape[1] + 1) // 2, "Threshold")
                names.append(f"{k}/{x.shape[1]}{'P' if target else 'A'}")
                marg = Counter()
                for col in x.T:
                    arr = np.bincount(col.astype(int) + 1, minlength=3)
                    marg[int(arr[1 + target]), int(arr[1 + target] + arr[0])] += 1
                require(
                    marg == Counter((s.lo, s.hi) for s in block.sites),
                    "Position count histogram",
                )
                yes.append(np.count_nonzero(x == target, 1) >= k)
                no.append(np.count_nonzero(x == 1 - target, 1) > x.shape[1] - k)
            require(row["rule"] == " ".join(names), "Displayed rule")
            flags = [int(np.all(yes, 0).sum()), int((~np.any(no, 0)).sum())]
        require(
            (event.n, event.lo, event.hi) == (len(values), *flags), "Label interval"
        )


def multiply(poly, pair):
    """Add one site's factor (denominator - numerator) + numerator z."""
    x, d = pair
    return [(d - x) * u + x * v for u, v in zip(poly + [0], [0] + poly, strict=True)]


def divide(poly, pair):
    """Remove an existing factor by exact integral polynomial division."""
    x, d = pair
    if x == d:
        require(not poly[0], "Broken leading zero")
        return poly[1:]
    values = []
    last = 0
    for p in poly[:-1]:
        y, r = divmod(p - x * last, d - x)
        require(r == 0 and y >= 0, "Nonintegral coefficient")
        values.append(y)
        last = y
    require(poly[-1] == x * last, "Broken trailing coefficient")
    return values


def exact_slide(u, a, b):
    # Input probabilities can be binary floats or exact empirical fractions.
    vals = [v.as_integer_ratio() for v in u]
    poly = [1]
    left = right = 0
    den = 1
    total = Fraction()
    independent = []
    mean = []
    for start, stop in zip(a, b, strict=True):
        while left < start and left < right:
            pair = vals[left]
            poly = divide(poly, pair)
            den //= pair[1]
            total -= Fraction(*pair)
            left += 1
        if left < start:
            left = right = start
        while right < stop:
            pair = vals[right]
            poly = multiply(poly, pair)
            total += Fraction(*pair)
            den *= pair[1]
            right += 1
        require(len(poly) == stop - start + 1 and sum(poly) == den, "Slide mass")
        independent.append(Fraction(sum(poly[len(poly) // 2 :]), den))
        mean.append(total / int(stop - start))
    return independent, mean


def frequencies(pos, p, width):
    """Compute all location scores exactly for the floating-point profile inputs."""
    starts = ranges(width)
    lengths = slide(np.isin(np.arange(-512, 512), pos).astype(int), width)[starts + 512]
    ok = lengths >= (3 if width == 15 else 10)
    starts = starts[ok]
    lengths = lengths[ok]
    a = np.searchsorted(pos, starts)
    b = a + lengths
    x, y = [exact_slide(u, a, b) for u in p]
    return (
        starts,
        lengths,
        np.asarray([x, y], dtype=float).transpose(1, 0, 2),
        {
            name: np.asarray(
                [v - u for u, v in zip(x[i], y[i], strict=True)], dtype=object
            )
            for i, name in enumerate(("independent", "mean"))
        },
    )


def score_placements(
    pos, p, groups, start, lengths, width, q, all_scores, calibration, loc
):
    """Check measured frequencies, exact shuffles, predictors and errors at every start."""

    def same(value, row, key):
        require(abs(float(row[key]) - value) < 1e-10, "Placement comparison " + key)

    require(int(loc["spans"]) == len(start), "Missing spans")
    a = np.searchsorted(pos, start)
    b = a + lengths
    measured = []
    for state in (False, True):
        stats = []
        shuffle = []
        for pair in groups:
            raw = []
            shuffled = []
            for x in pair:
                mat = x != 0 if state else x == 1
                grid = np.zeros((len(mat), 1024), dtype=int)
                grid[:, pos + 512] = mat
                count = slide(grid, width)[:, start + 512]
                raw.append((2 * count >= lengths).mean(0))
                totals = (Fraction(int(n), len(mat)) for n in mat.sum(0))
                expected = exact_slide(totals, a, b)[0]
                shuffled.append(list(map(float, expected)))
            stats.append(raw)
            shuffle.append(shuffled)
        val = np.mean(stats, axis=0)
        measured.append(val)
        end = "high" if state else "low"
        same(val.mean(), loc, "observed_" + end)
        same(np.mean(shuffle), loc, "shuffled_" + end)
    lo, hi = measured
    mid = (lo + hi) / 2
    independent, avg = q
    same(independent.mean(), loc, "independent")
    same(np.all(independent > 0.999, axis=0).mean(), loc, "both_certain")
    same(avg.mean(), loc, "mean")
    # Select kth largest by partial sort.
    common = np.column_stack(
        [
            np.partition(p[:, i:j], j - i - (j - i + 1) // 2, axis=1)[
                :, -((j - i + 1) // 2)
            ]
            for i, j in zip(a, b, strict=True)
        ]
    )
    shift = common - independent
    for key, matrix in (
        ("mean2", avg**2),
        ("response", mid),
        ("product", avg * mid),
        ("slope", shift * (mid - independent)),
        ("curve", shift**2),
    ):
        same(matrix.mean(), loc, key)
    models = {
        "common": common,
        "independent": independent,
        "mean": avg,
        "constant": np.full_like(avg, float(calibration["constant"])),
        "calibrated": np.clip(
            avg * float(calibration["slope"]) + float(calibration["intercept"]), 0, 1
        ),
    }
    interp = independent + shift * float(calibration["weight"])
    for (goal, baseline), saved in all_scores.items():
        x, y = models[baseline], interp
        if goal == "difference":
            x, y = x[1] - x[0], y[1] - y[0]
            endpoints = lo[1] - hi[0], hi[1] - lo[0]
        else:
            endpoints = lo, hi
        target = (endpoints[0] + endpoints[1]) / 2
        same(np.mean((x - target) ** 2), saved, "other")
        same(np.mean((y - target) ** 2), saved, "mix")
        gain = np.stack([(x - u) ** 2 - (y - u) ** 2 for u in endpoints])
        same(gain.min(0).mean(), saved, "low")
        same(gain.max(0).mean(), saved, "high")


def profiles(cache):
    errors = defaultdict(dict)
    for r in data(OUT / "losses.csv"):
        errors[r["region"], r["family"]][r["goal"], r["baseline"]] = r
    coefficients = {r["family"]: r for r in data(OUT / "coefficients.csv")}
    locations = {(r["region"], r["family"]): r for r in data(OUT / "placements.csv")}
    records = defaultdict(dict)
    for r in data(OUT / "profiles.csv.gz"):
        records[r["region"]][r["family"], r["rank"], r["target"]] = r
    for panel, key, pos, p, groups in sources(cache):
        group = records.pop(key)
        sets = dict(zip(ORDER[2:], [v for pair in groups for v in pair], strict=True))
        for name, width in (("short", 15), ("long", 147), ("site", 1)):
            if width == 1:
                start = pos
                lengths = np.ones(len(pos), dtype=int)
                scores = {"independent": p[1] - p[0]}
            else:
                start, lengths, predicted, scores = frequencies(pos, p, width)
                score_placements(
                    pos,
                    p,
                    groups,
                    start,
                    lengths,
                    width,
                    predicted,
                    errors.pop((key, name)),
                    coefficients[name],
                    locations.pop((key, name)),
                )
            for mode, delta in scores.items():
                selected = group[name, mode, "selected"]
                i = (start == int(selected["left"])).nonzero()[0].item()
                require(
                    i == int(abs(delta).argmax())
                    and int(selected["tied"])
                    == int((abs(delta) == abs(delta[i])).sum()),
                    "Different profile winner or ties",
                )
                j = min(
                    (j for j, x in enumerate(start) if start[i] * x < 0),
                    key=lambda j: (
                        abs(start[j] + start[i] + width - 1),
                        abs(lengths[j] - lengths[i]),
                        start[j],
                    ),
                )
                for k, kind in ((i, "selected"), (j, "mirror")):
                    r = group[name, mode, kind]
                    require(
                        r["panel"] == panel
                        and int(r["left"]) == start[k]
                        and int(r["right"]) == start[k] + width - 1
                        and isclose(
                            float(r["score"]),
                            float(delta[k]),
                            rel_tol=1e-7,
                            abs_tol=1e-80,
                        )
                        and int(r["direction"]) == np.sign(float(delta[i])),
                        "Profile score",
                    )
                    check_observed(r, pos, sets)
    require(not (records or errors or locations), "Profile selection incomplete")
    print("83 regions checked by independent polynomial evaluation", flush=True)


def audit(cache):
    records = defaultdict(dict)
    for r in data(OUT / "nominations.csv.gz"):
        records[r["region"]][r["family"]] = r
    for i, (key, pos, x, split) in enumerate(inputs(cache), 1):
        rows = records.pop(key)
        a, b = [x[u] for u in split.pilot]
        masks = pair_rows(pos, a, b, rows)
        sets = dict(
            zip(
                ORDER,
                [
                    x[j]
                    for pair in (split.pilot, split.forward, split.reverse)
                    for j in pair
                ],
                strict=True,
            )
        )
        for r in rows.values():
            check_observed(r, pos, sets, masks)
        if i % 50 == 0:
            print(i, "regions checked", flush=True)
    require(not records, "Incomplete measurement replay")
    print(
        "236 regions checked by raw bits, matching and direct sliding windows",
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--profiles", type=Path)
    cli.add_argument("--field", type=Path)
    args = cli.parse_args()
    if not (args.profiles or args.field):
        cli.error("Provide at least one data source")
    if args.profiles:
        profiles(args.profiles)
    if args.field:
        audit(args.field)
