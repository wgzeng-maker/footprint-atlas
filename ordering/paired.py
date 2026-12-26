"""A two-site label can change even if the two sites keep the same odds ratio."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import chain
import numpy as np

from activation.extract import require
from activation.tables import table
from footprint_atlas import annotation as ann, data, shapes, within_scan, resolution
from footprint_atlas.dominance import upper_tail
from . import edits
from .reporters import RESULTS

EVENT = Fraction(1, 8 * 20 * edits.SIZE)
PAIR = Fraction(1, 2 * 20 * edits.SIZE)


def histogram(x, columns, measured=False):
    a = x[:, columns].astype(int)
    radix = 3 if measured else 2
    if measured:
        a[a == -1] = 2
    require(((a >= 0) & (a < radix)).all(), "Bad pair digits")
    groups = np.bincount(a @ np.array([radix, 1]), minlength=radix**2)
    return tuple(map(int, groups))


def encode(rows):
    return "|".join(str(int(x)) for x in rows)


def indices(rule, w):
    mask = 0
    for code in rule.clauses:
        mask |= code
    return [j for j in range(w) if (mask >> (w - 1 - j)) & 1]


def assess(a, b, kind, sign):
    size = sum(a)
    require(len(a) == len(b) == 4 and size == sum(b) > 0, "Unbalanced pair counts")
    dist = resolution.law(a, b)
    # Moving one 11 from reference to edited changes the difference by two counts.
    factor = sign * (1 if kind == "and" else -1)
    event = 3 if kind == "and" else 0
    observed = Fraction(factor * (b[event] - a[event]), size)
    expected = observed + 2 * factor * dist.mean_shift / size
    ends = [
        observed + Fraction(2 * factor * d, size)
        for d in (dist.start, dist.start + len(dist.weights) - 1)
    ]
    require(min(ends) <= expected <= max(ends), "Change outside the support")
    return dict(
        observed=observed,
        expected=expected,
        excess=observed - expected,
        low=min(ends),
        high=max(ends),
        tail=dist.tail(factor),
        minimum=dist.endpoint(factor),
    )


def pair_results(grid, rule, ref, alt):
    w = len(grid.sites)
    cols = indices(rule.rule, w)
    out = dict(
        kind="site" if cols else "never",
        sites=encode(grid.sites[cols]),
        original=None,
        reference=None,
        alternative=None,
        observed=None,
        expected=None,
        excess=None,
        low=None,
        high=None,
        tail="1",
        minimum="1",
        passes=0,
    )
    if len(cols) < 2:
        return out
    require(len(cols) == 2, "Expected a pair")
    kind = "and" if len(rule.rule.clauses) == 1 else "or"
    a, b = [tuple(histogram(half, cols) for half in np.split(x, 2)) for x in (ref, alt)]
    original = histogram(grid.original, cols, True) if grid.original is not None else ()
    parts = [assess(a[i], b[1 - i], kind, rule.sign) for i in (0, 1)]
    out.update(
        kind=kind,
        original=encode(original),
        reference=encode(chain(*a)),
        alternative=encode(chain(*b)),
    )
    for name in ("observed", "expected", "excess", "low", "high"):
        out[name] = float(sum(r[name] for r in parts) / 2)
    for name in ("tail", "minimum"):
        out[name] = format(float(max(r[name] for r in parts)), ".12g")
    out["passes"] = int(max(r["tail"] for r in parts) <= PAIR)
    return out


def assess_extra(hists, entry):
    a, b = hists
    n = sum(a[0].values())
    hits = []
    effects = []
    tails = []
    for i in range(2):
        x, y = a[i], b[1 - i]
        require(sum(x.values()) == sum(y.values()) == n, "Reserve halves mismatch")
        u, v = entry.rule.count(x), entry.rule.count(y)
        hits.extend((u, v))
        effects.append(Fraction((v - u) * entry.sign, n))
        tails.append(
            upper_tail(u, n, v, n) if entry.sign > 0 else upper_tail(v, n, u, n)
        )
    return dict(
        size=n,
        hits=encode(hits),
        effect=float(sum(effects) / 2),
        weakest=float(min(effects)),
        tail=format(float(max(tails)), ".12g"),
        passed=int(min(effects) >= Fraction(1, 20) and max(tails) <= EVENT),
    )


def run():
    archive = sorted(data.files("archive"), key=lambda w: w.name)
    extras = within_scan.supplements(archive)
    prior = {(r["edit"], r["family"], r["direction"]): r for r in edits.read()}
    pairs = []
    checks = []
    for w in archive:
        grid = shapes.prepare(w)
        ref = ann.measured(grid.original)
        for v, tag in enumerate(grid.tags[1:], 1):
            case = w.key(tag)
            supplemental = None
            if tag in extras.get(w.name, {}):
                rows = extras[w.name]
                n = len(rows[tag])
                require(
                    n % 32 == 0
                    and n <= len(rows["WT"])
                    and np.array_equal(w.positions["WT"], w.positions[tag]),
                    "Reserve pairing changed",
                )
                ix = np.searchsorted(w.positions["WT"], grid.sites)
                supplemental = [rows[t][:n, ix] for t in ("WT", tag)]
                counts = [
                    [ann.words(arr) for arr in np.split(x, 2)] for x in supplemental
                ]
            chosen = ann.choose(grid, v, ref)
            for entry in chosen:
                before = prior[case, entry.family, entry.direction]
                require(ann.digest(entry.rule) == before["fingerprint"], "Rule changed")
                base = dict(
                    edit=case, direction=entry.direction, selected=int(before["passed"])
                )
                if entry.family == "pair":
                    result = pair_results(grid, entry, *grid.versions[[0, v], 64:192])
                    if result["observed"] is not None:
                        require(
                            float(before["later"]) == result["observed"],
                            "Pair count mismatch",
                        )
                    pairs.append(dict(**base, source="first", **result))
                if supplemental is not None:
                    test = assess_extra(counts, entry)
                    checks.append(dict(**base, family=entry.family, **test))
                    if entry.family == "pair":
                        result = pair_results(grid, entry, *supplemental)
                        if result["observed"] is not None:
                            require(
                                abs(test["effect"] - result["observed"]) < 1e-12,
                                "Extra counts",
                            )
                        pairs.append(dict(**base, source="reserve", **result))
    require(len(pairs) == 1686 and len(checks) == 808, "Missing comparisons")
    return dict(pair_effects=pairs, reserve=checks)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    out = run()
    for k, v in out.items():
        table(k, v, opts.write, RESULTS)
    for src in ("first", "reserve"):
        rows = [r for r in out["pair_effects"] if r["source"] == src]
        print(
            src,
            Counter(r["kind"] for r in rows),
            sum(r["passes"] for r in rows),
            "beyond margins,",
            sum(float(r["minimum"]) <= float(PAIR) for r in rows),
            "possible",
        )
    for fam in ann.FAMILIES:
        rows = [r for r in out["reserve"] if r["family"] == fam]
        print(fam, Counter((r["selected"], r["passed"]) for r in rows))
    print("Examples")
    for r in out["pair_effects"]:
        if r["edit"] in ("W29-C918G", "R01-C917A", "W89-G1113C") and r["selected"]:
            print(*r.values())


if __name__ == "__main__":
    main()
