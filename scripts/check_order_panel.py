"""Recount the mouse annotations using column bits, matching and direct binomial weights."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, isclose

from check_labels import ROOT, OUT, load, rows, require
from association.terminal import inputs
from hidden.audit import rows as gz_rows

FULL = 397028


def extra(archive):
    """Extra bits are stored in row-major little-endian order."""
    out = {}
    for row in gz_rows("extra.csv.gz", ROOT / "hidden"):
        w, v, n = row["window"], row["version"], int(row["n"])
        sites = sorted(archive[w][v])
        flat = "".join(f"{i:08b}"[::-1] for i in bytes.fromhex(row["calls"]))
        require(len(flat) == len(sites) * n)
        out[w, v] = (
            n,
            {p: int(flat[j :: len(sites)][::-1], 2) for j, p in enumerate(sites)},
        )
    return out


def width(n):
    return (1 << n) - 1


def row_words(x, sites, n):
    bits = [f"{x[s] & width(n):0{n}b}" for s in sites]
    return [int("".join(k), 2) for k in zip(*bits, strict=True)]


def by_matching(first, second):
    """Match each positive row with a different negative superset if possible.

    Repeated rows are separate vertices. After augmenting, start at unmatched
    positives and trace alternating paths to find forced positives.
    """
    edges = [[j for j, y in enumerate(first) if y | x == y] for x in second]
    owner = {}

    def take(i, seen):
        for j in edges[i]:
            if j not in seen:
                seen.add(j)
                if j not in owner or take(owner[j], seen):
                    owner[j] = i
                    return True
        return False

    for i in range(len(second)):
        take(i, set())
    forced = set(range(len(second))) - set(owner.values())
    optimum = len(forced)
    pending = list(forced)
    while pending:
        for j in edges[pending.pop()]:
            k = owner[j]
            if k not in forced:
                forced.add(k)
                pending.append(k)
    incl = {second[i] for i in forced}
    return optimum, {x for x in incl if not any(x != y and x & y == y for y in incl)}


def short_candidates(x, y, sites):
    """Return counts in the pilot and the pooled later draws for every small rule."""
    a, b = [list(map(v.get, sites)) for v in (x, y)]
    bits = [1 << i for i in reversed(range(len(sites)))]

    def record(m, old, new):
        effect = (new & width(64)).bit_count() - (old & width(64)).bit_count()
        check = (new >> 64).bit_count() - (old >> 64).bit_count()
        return effect, check, m

    single = [(0, 0, ())]
    both, either = [], []
    for i, code in enumerate(bits):
        single.append(record((code,), a[i], b[i]))
        for j in range(i + 1, len(bits)):
            other = bits[j]
            both.append(record((code | other,), a[i] & a[j], b[i] & b[j]))
            either.append(record((code, other), a[i] | a[j], b[i] | b[j]))
    sums = []
    for hist in (x, y):
        words = row_words(hist, sites, 192)
        sums.append(Counter((i < 128, x.bit_count()) for i, x in enumerate(words)))
    total = [(0, 0, 0)]
    small = large = 0
    for i in range(len(bits), 0, -1):
        small += sums[1][False, i] - sums[0][False, i]
        large += sums[1][True, i] - sums[0][True, i]
        total.append((small, large, i))
    return {
        "count": total[:1] + total[:0:-1],
        "site": single,
        "pair": single + both + either,
    }


def positive(words, threshold, masks):
    if threshold:
        return sum(k.bit_count() >= threshold for k in words)
    return sum(any(k & m == m for m in masks) for k in words)


def fisher(u, v, n):
    # Count allocations to the first group conditional on the total.
    size = u + v
    return Fraction(
        sum(
            comb(size, k) * comb(2 * n - size, n - k)
            for k in range(max(0, size - n), u + 1)
        ),
        comb(2 * n, n),
    )


def match_p(expected, actual):
    require(isclose(float(expected), float(actual), rel_tol=1e-10, abs_tol=0))


def check_labels(doc, archive, original, supplement):
    other = {(r["edit"], r["direction"], r["family"]): r for r in rows("reserve.csv")}
    nr = 0
    for edit in doc["edits"]:
        w, tag = edit["edit"].split("-", 1)
        changes = {int(t[1:-1]) for t in archive[w] if t != "WT" and "+" not in t}
        x, y = archive[w]["WT"], archive[w][tag]
        sites = sorted(s for s in x if min(abs(s - c) for c in changes) > 5)
        require(len(sites) == edit["positions"] and set(x) == set(y))
        z = short_candidates(x, y, sites)
        first, second = (row_words(t, sites, 192)[::-1] for t in (x, y))
        obs = list(zip(*(original[w][s] for s in sites), strict=True))
        lo = [int("".join("1" if u == 2 else "0" for u in t), 2) for t in obs]
        hi = [int("".join("0" if u == 1 else "1" for u in t), 2) for t in obs]
        later = None
        if (w, tag) in supplement:
            n = supplement[w, tag][0]
            later = [
                row_words(supplement[w, v][1], sites, n)[::-1] for v in ("WT", tag)
            ]
        for r in edit["rules"]:
            nr += 1
            m = tuple(int(k, 16) for k in r["masks"])
            t = r["threshold"]
            sign = 1 if r["direction"] == "more" else -1
            fam = r["family"]
            optimum = int(64 * r["early"])
            if fam == "full":
                u, v = first[:64], second[:64]
                value, clause = by_matching(u, v) if sign == 1 else by_matching(v, u)
                require(value == optimum and clause == set(m))
            else:
                candidates = z[fam]
                best = max(sign * h for h, _, _ in candidates)
                ties = [(q * sign, k) for h, q, k in candidates if sign * h == best]
                require(best == optimum and ties[0][1] == (t if fam == "count" else m))
                require(
                    (min(ties)[0], max(ties)[0]) == (128 * r["low"], 128 * r["high"])
                )

            def yes(words):
                return positive(words, t, m)

            a, b = yes(lo), yes(hi)
            require(
                (a, len(lo) - b, b - a)
                == (r["original_yes"], r["original_no"], r["original_unknown"])
            )
            tails = []
            for k, i, j in (("early", 0, 0), ("first", 64, 128), ("second", 128, 64)):
                u, v = yes(first[i : i + 64]), yes(second[j : j + 64])
                require((u, v) == (r[k + "_ref"], r[k + "_alt"]))
                if i:
                    tails.append(fisher(u, v, 64) if sign > 0 else fisher(v, u, 64))
            match_p(max(tails), r["p"])
            repeated = min(r["early"], r["weakest"]) >= 0.05
            require(
                r["passed"] == int(repeated and max(tails) <= Fraction(1, 20 * 8 * 742))
            )
            if later:
                row = other.pop((edit["edit"], r["direction"], fam))
                k = n // 2
                hits = [
                    yes(later[v][i : i + k])
                    for v, i in ((0, 0), (1, k), (0, k), (1, 0))
                ]
                require(hits == split(row["hits"]) and k == int(row["size"]))
    require(nr == 5936 and not other)
    print(
        "Matched 5,936 discovery rules, all three batches, original calls and 808 follow-ups.",
        flush=True,
    )


def split(s):
    return list(map(int, s.split("|")))


def column_counts(v, i, j, k, start=0):
    mask = width(k)
    data = []
    for z in (start, start + k):
        x, y = (v[s] >> z & mask for s in (i, j))
        data.extend(
            (
                k - (x | y).bit_count(),
                (y & ~x).bit_count(),
                (x & ~y).bit_count(),
                (x & y).bit_count(),
            )
        )
    return data


@cache
def choose(n):
    """Binomial coefficients, keeping only one copy of each large integer."""
    half = [1]
    for i in range(n // 2):
        half.append(half[-1] * (n - i) // (i + 1))
    return half + half[(n % 2) - 2 :: -1]


def direct(first, second):
    # Enumerate possible counts of 11 in the first group. Compare directly
    # with the observed count. Larger values mean lower edited association.
    a, b, c, d = first
    e, f, g, h = second
    u, v, w, z = choose(a + e), choose(b + f), choose(c + g), choose(d + h)
    start = -min(a, d, f, g)
    stop = min(b, c, e, h)
    weights = [
        u[a + i] * v[b - i] * w[c - i] * z[d + i] for i in range(start, stop + 1)
    ]
    return (
        sum(weights),
        sum(weights[-start:]),
        sum(weights[: 1 - start]),
        weights[-1],
        weights[0],
    )


def combined(a, b, k):
    # combine directional evidence without rounding
    t = a[0] * b[0]
    lo = max(a[k] * b[0], b[k] * a[0])
    hi = max(a[k + 1] * b[0], b[k + 1] * a[0])
    return (-1, lo, t) if lo < hi else (1, hi, t)


def pairs(archive, original, supplement):
    late = {(r["edit"], int(r["left"]), int(r["right"])): r for r in rows("nearby.csv")}
    seen = can = 0
    for r in rows("all_pairs.csv"):
        w, tag = r["edit"].split("-", 1)
        x = supplement[w, "WT"][1]
        n, y = supplement[w, tag]
        sites = sorted(p for p in x if abs(p - int(tag[1:-1])) > 5)
        require(n == int(r["depth"]) and len(sites) == int(r["positions"]))
        possible = hits = count = 0
        best = None
        for i, j in combinations(sites, 2):
            a, b = [column_counts(v, i, j, n // 2) for v in (x, y)]
            p, q = direct(a[:4], b[4:]), direct(a[4:], b[:4])
            sign, num, den = combined(p, q, 1)
            _, u, v = combined(p, q, 3)
            count += 1
            hits += 40 * FULL * num <= den
            possible += 40 * FULL * u <= v
            if best is None or num * best[1] < den * best[0]:
                best = (num, den, i, j)
            records = []
            if (i, j) == (int(r["left"]), int(r["right"])):
                records.append(r)
            k = r["edit"], i, j
            if k in late:
                records.append(late.pop(k))
            for arow in records:
                require(
                    a == split(arow["reference"]) and b == split(arow["alternative"])
                )
                obs = Counter(zip(original[w][i], original[w][j], strict=True))
                require(
                    [obs[f, g] for f in (1, 2, 0) for g in (1, 2, 0)]
                    == split(arow["original"])
                )
                require(sign == int(arow["direction"]))
                match_p(num / den, arow["tail"])
                match_p(u / v, arow["endpoint"])
                match_p(min(1, 2 * FULL * num / den), arow["adjusted"])
        require(best[2:] == (int(r["left"]), int(r["right"])))
        require(
            (count, possible, hits)
            == tuple(int(r[k]) for k in ("pairs", "possible", "significant"))
        )
        seen += count
        can += possible
    require(seen == FULL and can == 374412 and not late)
    print(
        "Recounted all 397,028 comparisons, their optima, attainable tails and nearby alternatives."
    )


def main():
    x, y = inputs()
    d = extra(x)
    check_labels(load(OUT / "explore.html"), x, y, d)
    pairs(x, y, d)


if __name__ == "__main__":
    main()
