"""Compare outcomes for independent draws that have the same binary pattern.

A question mark allows either bit. Compatible partial observations need not be
assigned identically. The conservative bounds even allow a read's completion to
depend on which other read it is compared with. No enumeration of completions.
"""

import csv
from collections import Counter, defaultdict
from math import exp, fsum, log, log1p
from numbers import Integral

COLUMNS = ("pattern", "outcome", "early", "late")
GRID = (1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4)


def compatible(left, right):
    """Indices of every possible match and whether equality is forced.

    Inputs are distinct observed pattern keys. Python integer bitsets index
    conflicting positions on the right, without generating 2**width labels.
    """
    if not left or not right:
        return
    width = len(left[0])
    for keys in (left, right):
        if (
            len(keys) != len(set(keys))
            or not width
            or any(len(x) != width or set(x) - set("01?") for x in keys)
        ):
            raise ValueError(
                "Need unique, equal-width binary patterns, with ? for a missing bit"
            )
    conflict = [[0, 0] for _ in range(width)]
    complete = 0
    for j, x in enumerate(right):
        bit = 1 << j
        if "?" not in x:
            complete |= bit
        for k, t in enumerate(x):
            if t != "?":
                conflict[k][t == "0"] |= bit
    union = (1 << len(right)) - 1
    for i, x in enumerate(left):
        ok = union
        for k, t in enumerate(x):
            if t != "?":
                ok &= ~conflict[k][t == "1"]
            if not ok:
                break
        known = "?" not in x
        while ok:
            bit = ok & -ok
            yield i, bit.bit_length() - 1, known and bool(bit & complete)
            ok ^= bit


def endpoint(fixed, extra, *, upper=False):
    """Extreme average of all forced scores plus any subset of optional scores."""
    size = sum(fixed.values())
    total = sum(k * v for k, v in fixed.items())
    for k, n in sorted(extra.items(), reverse=upper):
        if not n:
            continue
        if size and ((k * size <= total) if upper else (k * size >= total)):
            break
        size += n
        total += n * k
    return total / size if size else None


def log_evidence(win, loss, early, late, *, depth=1.0):
    """Log of a lower bound on an e-value for no positive matched shift.

    Use only for binary scores in {-1,0,+1}. Each observation would enter once
    per random disjoint pairing. The average over pairings dominates its
    geometric mean. The full cross product estimates the latter exactly.
    """
    if (
        not 0 < depth <= 1
        or min(early, late) <= 0
        or win < 0
        or loss < 0
        or win + loss > early * late
    ):
        raise ValueError("Invalid matched-pair table")

    def score(t):
        return depth * (win * log1p(t) + loss * log1p(-t)) / max(early, late)

    values = [score(t) for t in GRID]
    top = max(values)
    return top + log(fsum(exp(x - top) for x in values) / len(values))


def binary(rows):
    """Summarize (pattern, outcome in 0/1/?, early count, late count) records."""
    data = [defaultdict(Counter) for _ in range(2)]
    size = [0, 0]
    width = None
    seen = set()
    for pat, y, n, m in rows:
        if width is None and isinstance(pat, str):
            width = len(pat)
        if (
            not isinstance(pat, str)
            or not pat
            or len(pat) != width
            or set(pat) - set("01?")
            or y not in ("0", "1", "?")
            or (pat, y) in seen
        ):
            raise ValueError(
                "Use distinct pattern/outcome rows with equal-width patterns and symbols 0, 1 or ?"
            )
        seen.add((pat, y))
        for i, qty in enumerate((n, m)):
            if not isinstance(qty, Integral) or isinstance(qty, bool) or qty < 0:
                raise ValueError("Counts must be nonnegative integers")
            if qty:
                data[i][pat][y] += int(qty)
                size[i] += int(qty)
    if min(size) < 1:
        raise ValueError("Both samples need observations")
    early, late = data
    a, b = list(early), list(late)
    complete = sum(early[x]["0"] + early[x]["1"] for x in a if "?" not in x)
    final = sum(late[x]["0"] + late[x]["1"] for x in b if "?" not in x)
    sure, option = Counter(), Counter()
    scores = Counter()
    certain = Counter()
    for i, j, forced in compatible(a, b):
        x, z = early[a[i]], late[b[j]]
        target = sure if forced else option
        for left, n in x.items():
            for right, m in z.items():
                lo = int(right == "1") - int(left != "0")
                hi = int(right != "0") - int(left == "1")
                target[lo, hi] += n * m
                if forced and lo == hi:
                    scores[lo] += n * m
                    certain[a[i]] += n * m
    nl, nr = size
    total = nl * nr
    joined = sum(scores.values())

    def limits(which):
        def project(cells):
            hist = Counter()
            for k, v in cells.items():
                hist[k[which]] += v
            return hist

        return project(sure), project(option)

    low, maybe = limits(0)
    mandatory = sum(sure.values())
    possible = mandatory + sum(option.values())
    return dict(
        early=nl,
        late=nr,
        complete_early=complete,
        complete_late=final,
        matched_complete=joined,
        complete_effect=(scores[1] - scores[-1]) / joined if joined else None,
        dominant_share=max(certain.values()) / joined if joined else None,
        forced_fraction=mandatory / total,
        possible_fraction=possible / total,
        lower=endpoint(low, maybe) if mandatory else None,
        upper=endpoint(*limits(1), upper=True) if mandatory else None,
        guaranteed_wins=low[1],
        possible_losses=low[-1] + maybe[-1],
        log_e_lower=log_evidence(low[1], low[-1] + maybe[-1], nl, nr),
    )


def from_csv(stream, *, consistent=False):
    try:
        src = csv.reader(stream, strict=True)
        if next(src, None) != list(COLUMNS):
            raise ValueError("Use CSV header " + ",".join(COLUMNS))

        def parse():
            for line, r in enumerate(src, 2):
                if len(r) != 4 or not all(x.isascii() and x.isdecimal() for x in r[2:]):
                    raise ValueError(f"Invalid counts or columns in row {line}")
                yield r[0], r[1], int(r[2]), int(r[3])

        rows = list(parse())
        result = binary(rows)
        if consistent and result["forced_fraction"]:
            try:
                from . import completions
            except ImportError as exc:
                raise ValueError(
                    "Use --consistent with NumPy installed and Python site packages enabled"
                ) from exc
            result["consistent"] = completions.limits(rows, result)
        return result
    except csv.Error as e:
        raise ValueError("Malformed pattern CSV") from e


def show(r):
    print("Two independent draws with the same pattern, late minus early")
    print(
        f"  Complete observations   {r['complete_early']:,} of {r['early']:,} early"
        f"   {r['complete_late']:,} of {r['late']:,} late"
    )
    if r["complete_effect"] is not None:
        print(f"  Among complete matches  {100 * r['complete_effect']:+.2f} points")
        print(f"  Largest pattern share   {r['dominant_share']:.1%} of these matches")
    else:
        print("  No matches with both outcomes and both patterns fully observed.")
    print(
        f"  Fraction matching       {r['forced_fraction']:.2%} to {r['possible_fraction']:.2%}"
    )
    if r["lower"] is None:
        print("  Unresolved. No pair is guaranteed to match.")
    else:
        print(
            f"  With incomplete calls   {100 * r['lower']:+.2f} to {100 * r['upper']:+.2f} points"
        )
    if "consistent" in r:
        x = r["consistent"]
        print("  One completion per record")
        print(
            f"    Guaranteed limits     {100 * x['lower']:+.3f} to {100 * x['upper']:+.3f} points"
        )
        print(
            f"    Feasible examples     {100 * x['feasible_low']:+.3f} and {100 * x['feasible_high']:+.3f} points"
        )
        print(
            "    "
            + {
                "positive": "Every permitted completion gives a positive difference.",
                "negative": "Every permitted completion gives a negative difference.",
                "both_signs": "Both positive and negative differences are possible.",
                "zero": "Every permitted completion gives zero difference.",
                "zero_possible": "A zero difference is possible.",
                "unresolved": "The sign remains unresolved.",
            }[x["decision"]]
        )
    print("Conservative empirical bounds. Common patterns get more weight.")
    print("Pairs reuse observations. They do not increase biological replication.")
