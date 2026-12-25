"""Check disjoint pairs independently and integrate over random matchings exactly."""

import argparse
import csv
import hashlib
from itertools import permutations, combinations, groupby
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

from run import HERE, ROOT, GROUPS, MODES, read, save


def human_rule():
    values = [[] for _ in range(6)]
    with (ROOT / "fiber/results/matched_bands.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            values[int(r["band"])].append(float(r["slope"]))
    if not all(len(x) == 2 for x in values):
        raise ValueError("Human rule changed")
    return np.array([sum(x) / 2 for x in values])


def verify(r, **expect):
    for k, v in expect.items():
        if not isclose(float(r[k]), float(v), abs_tol=1e-10, rel_tol=1e-9):
            raise ValueError(f"Disagreement in {k} at {r['region']}")


def probability(n):
    """Chance of a given pair in a random disjoint matching of n individuals."""
    if n < 2:
        raise ValueError("Need at least two")
    return 1 / (n - 1 + n % 2)


def pair_data(window, group, mode, archived, beta):
    positions = {int(p) - 1024: i for i, p in enumerate(window.p)}
    columns = window.x.T

    def indices(sign):
        sites = [sign * d for d in range(33, 129) if sign * d in positions]
        if mode == "five":
            sites.sort(key=lambda d: int(np.count_nonzero(columns[positions[d]] < 0)))
            sites = sites[:5]
        return [positions[d] for d in sites]

    left, right = indices(-1), indices(1)
    mirrors = [
        (positions[-d], positions[d], (d - 129) // 64)
        for d in range(129, 512)
        if -d in positions and d in positions
    ]
    verify(
        archived,
        left=len(left),
        right=len(right),
        mirrors=len(mirrors),
        molecules=len(window.x),
    )
    if min(len(left), len(right)) < 5:
        verify(archived, matched=0, scored=0, complete=0)
        return None
    # Build the strata independently from integer protection counts.
    records = []
    for i, identifier in enumerate(window.index):
        row = window.x[i]
        if any(row[j] < 0 for j in left + right):
            continue
        a = sum(int(row[j]) for j in left)
        b = sum(int(row[j]) for j in right)
        key = (a + b, 2 * a >= len(left), 2 * b >= len(right))
        rid = "|".join(("atlas-flank-1", group, window.key, str(identifier)))
        records.append((key, hashlib.sha256(rid.encode()).hexdigest(), i, a))
    verify(archived, complete=len(records))
    matched = tied = used = 0
    total = np.zeros((3, 6))
    exact = np.zeros_like(total)
    weight = 0.0
    for _, g in groupby(sorted(records), key=lambda r: r[0]):
        pool = list(g)
        n = len(pool)
        if n < 2:
            continue
        matched += n // 2
        per_pair = probability(n)
        for i, j in combinations(range(n), 2):
            original = i % 2 == 0 and j == i + 1
            _, _, a, protected = pool[i]
            _, _, b, other = pool[j]
            if protected == other:
                tied += int(original)
                continue
            # Total is fixed: the right-side count difference has the opposite sign.
            delta = (protected - other) * (1 / len(left) + 1 / len(right))
            scores = {}
            for lcol, rcol, band in mirrors:
                m1, m2, m3, m4 = (
                    int(columns[lcol, a]),
                    int(columns[rcol, a]),
                    int(columns[lcol, b]),
                    int(columns[rcol, b]),
                )
                if min(m1, m2, m3, m4) < 0:
                    continue
                scores.setdefault(band, []).append(m1 - m2 - m3 + m4)
            if not scores:
                continue
            used += int(original)
            weight += per_pair
            for band, values in scores.items():
                y = sum(values) / len(values)
                vals = np.array([y * y, delta * y, delta * delta]) / len(scores)
                if original:
                    total[:, band] += vals
                exact[:, band] += vals * per_pair
    verify(archived, matched=matched, tied=tied, scored=used)
    if used:
        yy, xy, xx = total / used
        gain = 2 * xy @ beta - xx @ (beta**2)
        verify(
            archived,
            baseline=yy.sum(),
            gain=gain,
            alignment=xy @ beta,
            forecast=yy.sum() - gain,
        )
    if not weight:
        return None
    return exact / weight, int(used > 0), weight


def distribution(gain, rng):
    samples = []
    for _ in range(20):
        samples.extend(
            gain[rng.integers(len(gain), size=(500, len(gain)))].mean(axis=1)
        )
    return np.array(samples)


def summarize(entries, beta, group, mode, restrict):
    by_region = np.stack([r for r, t, w in entries if t or not restrict])
    yy, xy, xx = by_region.transpose(1, 0, 2)
    gain = 2 * xy @ beta - xx @ (beta * beta)
    flat = beta.mean()
    simple = 2 * xy.sum(axis=1) * flat - xx.sum(axis=1) * flat**2
    bm = np.array(list(permutations(beta)))
    measures = 2 * bm @ xy.mean(axis=0) - (bm**2) @ xx.mean(axis=0)
    if not np.isclose(measures[0], gain.mean()):
        raise ValueError("The first ordering should be the fitted rule")
    rng = np.random.default_rng(25881)
    lo, hi = np.quantile(distribution(gain, rng), [0.025, 0.975])
    better = int((measures > measures[0] + 1e-12).sum())
    row = dict(
        group=group,
        mode=mode,
        scope="shared" if restrict else "all",
        regions=len(gain),
        expected_pairs=sum(w for _, t, w in entries if t or not restrict),
        baseline=yy.sum(axis=1).mean(),
        gain=gain.mean(),
        lower=lo,
        upper=hi,
        flat_gain=simple.mean(),
        rank=1 + better,
        orders=len(measures),
    )
    for i, c in enumerate((2 * xy * beta - xx * beta**2).mean(axis=0)):
        row["band_" + str(i)] = c
    return row, gain


def main(dest):
    beta = human_rule()
    with (HERE / "results/regions.csv").open(newline="") as f:
        archive = {(r["group"], r["mode"], r["region"]): r for r in csv.DictReader(f)}
    totals = []
    gains = {}
    for group in GROUPS:
        windows = list(read(ROOT / "reliability/inputs" / (group + ".bin.gz")))
        for mode in MODES:
            entries = []
            disjoint = []
            for w in windows:
                saved = archive.pop((group, mode, w.key))
                result = pair_data(w, group, mode, saved, beta)
                if result is not None:
                    entries.append(result)
                if int(saved["scored"]):
                    disjoint.append(float(saved["gain"]))
            gains[group, mode, "disjoint"] = np.array(disjoint)
            for restrict in (False, True):
                row, z = summarize(entries, beta, group, mode, restrict)
                totals.append(row)
                gains[group, mode, row["scope"]] = z
            print("Verified", group, mode, flush=True)
    if archive:
        raise ValueError("Extra archived rows")
    differences = []
    for mode in MODES:
        for scope in ("disjoint", "all", "shared"):
            rng = np.random.default_rng(25881)
            a, b = [gains[g, mode, scope] for g in GROUPS]
            lo, hi = np.quantile(
                distribution(a, rng) - distribution(b, rng), [0.025, 0.975]
            )
            differences.append(
                dict(
                    mode=mode,
                    scope=scope,
                    active_n=len(a),
                    bg_n=len(b),
                    active_minus_background=a.mean() - b.mean(),
                    lower=lo,
                    upper=hi,
                )
            )
    save(dest / "matching.csv", totals)
    save(dest / "difference.csv", differences)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    opts = ap.parse_args()
    if opts.out:
        opts.out.mkdir(parents=True, exist_ok=False)
        main(opts.out)
    else:
        with TemporaryDirectory() as tmp:
            main(Path(tmp))
            for filename in ("matching.csv", "difference.csv"):
                if (Path(tmp) / filename).read_bytes() != (
                    HERE / "results" / filename
                ).read_bytes():
                    raise ValueError("Different matching result in " + filename)
        print("Verified the all-matching analysis.")
