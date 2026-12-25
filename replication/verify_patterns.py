"""Second, standard-library enumeration by splitting the four A/B groups.

For each A/B group allocate C positives and D positives using their two
margins with A and B. Only the within-group overlaps remain undetermined.
The C/D table fixes their sum. This does not use the intersection inversion
in beyond.py.
"""

from collections import Counter, defaultdict
from itertools import product, combinations
from math import factorial, log, prod, isclose
from pathlib import Path

from verify_pairs import rows, require, GRID

RESULTS = Path(__file__).resolve().parent / "results"


def project(h):
    return tuple(
        tuple(
            sum(t for i, t in enumerate(h) if (i & mask) == mark)
            for mark in (0, b, a, mask)
        )
        for a, b in combinations((8, 4, 2, 1), 2)
        for mask in (a | b,)
    )


def split(total, both_a, both_b, counts):
    for ab in range(counts[3] + 1):
        values = total - both_a - both_b + ab, both_b - ab, both_a - ab, ab
        if all(0 <= n <= k for n, k in zip(values, counts, strict=True)):
            yield values


def enumerate_histograms(h):
    ab, ac, ad, bc, bd, cd = project(h)
    c = split(cd[2] + cd[3], ac[3], bc[3], ab)
    d = split(cd[1] + cd[3], ad[3], bd[3], ab)
    for left, right in product(c, d):
        possible = [
            range(max(0, x + y - n), min(x, y) + 1)
            for n, x, y in zip(ab, left, right, strict=True)
        ]
        for a, b, e in product(*possible[:3]):
            f = cd[3] - a - b - e
            if f in possible[3]:
                yield tuple(
                    i
                    for n, x, y, z in zip(ab, left, right, (a, b, e, f), strict=True)
                    for i in (n - x - y + z, y - z, x - z, z)
                )


def total(h):
    return tuple(
        sum(n for i, n in enumerate(h) if i.bit_count() == k) for k in range(5)
    )


def measured():
    sites = defaultdict(list)
    for r in rows(GRID / "dual_sites.csv.gz"):
        sites[r["locus"]].append((int(r["offset"]), r["core"] == "1"))
    codes = defaultdict(Counter)
    for r in rows(GRID / "dual_fragments.csv.gz"):
        if r["library"] not in {"CII", "CI"}:
            continue
        k = r["locus"]
        bits = "".join(
            mark for mark, (_, core) in zip(r["calls"], sites[k], strict=True) if core
        )
        require(len(bits) == 4 and set(bits) <= set("oP"), "Missing core call")
        i = int(bits.replace("P", "1").replace("o", "0"), 2)
        for quality in ["primary", "tight"] if r["tight"] == "1" else ["primary"]:
            codes[k, r["library"], r["version"], quality][i] += 1
    positions = {k: [x for x, core in grid if core] for k, grid in sites.items()}
    return positions, codes


def difference(hists, obs):
    common = [min(c) for c in zip(*hists, strict=True)]

    def unique(h):
        return sorted(
            (i for i, n in enumerate(h) for _ in range(n - common[i])),
            key=lambda x: (x.bit_count(), x),
        )

    return [unique(h) for h in [obs, *[a for a in hists if a != obs]]]


def example():
    positions, codes = measured()
    c = codes["22", "CI", "B6", "primary"]
    h = tuple(c[j] for j in range(16))
    hist = list(enumerate_histograms(h))
    keep = [r for r in hist if total(r) == total(h)]
    require(len(hist) == 5 and len(keep) == 2 and h in keep, "Example has changed")
    return positions["22"], difference(keep, h)


def check(output=RESULTS):
    positions, codes = measured()
    forecasts = {}
    for r in rows(GRID / "pilot.csv.gz"):
        require(
            list(map(int, r["offsets"].split("|"))) == positions[r["locus"]],
            "Offset mismatch",
        )
        forecasts[r["locus"], r["version"]] = [float(r[f"p{i:04b}"]) for i in range(16)]
    n = 0
    for r in rows(output / "beyond_groups.csv"):
        k, lib, v, fixed = (
            r["locus"],
            r["library"],
            r["version"],
            r["fixed"] == "pairs_totals",
        )
        c = codes[k, lib, v, r["filter"]]
        h = tuple(c[i] for i in range(16))
        hs = [x for x in enumerate_histograms(h) if not fixed or total(x) == total(h)]
        require(
            h in hs and len(hs) == int(r["histograms"]), "Missing alternative histogram"
        )
        factor = prod(factorial(t) for t in total(h)) if fixed else factorial(sum(h))
        weights = {x: factor // prod(map(factorial, x)) for x in hs}
        require(
            weights[h] == int(r["same_histogram_copies"])
            and sum(weights.values()) == int(r["assignments"]),
            "Wrong multiplicity",
        )
        p = forecasts[k, v]
        q = forecasts[k, "CAST" if v == "B6" else "B6"]
        for field, w in [
            ("matched_gain", p),
            ("shared_gain", [(a * b) ** 0.5 for a, b in zip(p, q, strict=True)]),
        ]:
            evidence = sum(
                z * prod(t ** (m - s) for t, m, s in zip(w, x, h, strict=True))
                for x, z in weights.items()
            )
            require(
                isclose(
                    log(sum(weights.values()) / evidence), float(r[field]), abs_tol=1e-8
                ),
                "Score mismatch",
            )
        n += 1
    require(n == len(positions) * 16, "Incomplete pattern check")
    print(f"Independent enumeration agreed on {n:,} groups and conditions.")


if __name__ == "__main__":
    check()
