"""Aggregate conditional counts at the nominated short spans. No neural calls."""

import argparse
from itertools import product
from pathlib import Path
import numpy as np
from footprint_atlas.annotation import words
from footprint_atlas.patch_law import allocations, anchor_table, anchor_shift
from resolution.gather import inputs
from .gather import sources
from .tables import OUT, ORDER, data, emit, require, unpack


def collect(field, profiles, directory):
    rows = {
        r["region"]: r
        for r in data(directory / "nominations.csv.gz")
        if r["family"] == "short"
    }
    for key, pos, x, split in inputs(field):
        groups = [tuple(x[j] for j in side) for side in (split.forward, split.reverse)]
        scores = np.diff(np.stack([x[j].sum(0) for j in split.pilot]), axis=0)[0] / 16
        yield "field", key, pos, rows.pop(key), scores, groups
    require(not rows, "Missing measured nominees")
    model = {
        r["region"]: r
        for r in data(directory / "profiles.csv.gz")
        if r["family"] == "short"
        and r["rank"] == "independent"
        and r["target"] == "selected"
    }
    for panel, key, pos, p, groups in sources(profiles):
        yield panel, key, pos, model.pop(key), p[1] - p[0], groups
    require(not model, "Missing profile nominees")


def complete(x):
    """First complete rows. Then every full completion of all the partial rows."""
    fixed = words(x[(x >= 0).all(1)])
    yield fixed
    y = x[(x < 0).any(1)].copy()
    indices = np.where(y < 0)
    for bits in product((0, 1), repeat=len(indices[0])):
        y[indices] = bits
        yield fixed + words(y)


def text(x):
    return ":".join(map(str, x))


def codec(law):
    return text((law.low, *law.weights))


def conditional(a, b, k, bit, sign):
    groups = tuple(anchor_table(group, k, bit) for group in (a, b))
    ordered = groups if sign > 0 else groups[::-1]
    exact = allocations(a, b, k) if sign > 0 else allocations(b, a, k)
    return (groups, anchor_shift(*ordered), exact)


def stratum(name, key, side, tag, values, k, bit, sign):
    x, y = values
    holes = sum(int((q < 0).sum()) for q in values)
    require(holes <= 8 and sign in (-1, 1), "Outside the audited completion design")
    a, b = (list(complete(q)) for q in values)
    groups, anchor, joint = conditional(a[0], b[0], k, bit, sign)
    require(sum(groups[0]) and sum(groups[1]), "No complete rows")
    comparison = [set(), set()]
    options = 0
    cache = {
        (tuple(sorted(a[0].items())), tuple(sorted(b[0].items()))): (anchor, joint)
    }
    for s, t in product(a[1:], b[1:]):
        ident = tuple(sorted(s.items())), tuple(sorted(t.items()))
        if ident not in cache:
            cache[ident] = conditional(s, t, k, bit, sign)[1:]
        for laws, result in zip(comparison, cache[ident], strict=True):
            laws.add(codec(result))
        options += 1
    require(options == 2**holes, "Incomplete enumeration")
    return dict(
        panel=name,
        region=key,
        orientation=side,
        **tag,
        sign=sign,
        missing=holes,
        ref_total=len(x),
        alt_total=len(y),
        ref=text(groups[0]),
        alt=text(groups[1]),
        anchor=codec(anchor),
        sites=codec(joint),
        anchor_filled="|".join(sorted(comparison[0])),
        sites_filled="|".join(sorted(comparison[1])),
    )


def calculate(field, profiles, directory):
    seen = set()
    for i, (panel, key, pos, row, scores, groups) in enumerate(
        collect(field, profiles, directory), 1
    ):
        require(key not in seen, "Repeated region")
        seen.add(key)
        left, right = int(row["left"]), int(row["right"])
        mask = (pos >= left) & (pos <= right)
        k = (int(mask.sum()) + 1) // 2
        require(
            right - left == 14 and row["rule"] == f"{k}/{mask.sum()}P",
            "Target mismatch",
        )
        j = int(abs(scores[mask]).argmax())
        bit = 1 << (int(mask.sum()) - 1 - j)
        lead = int(pos[mask][j])
        tag = dict(
            left=left,
            right=right,
            sites_count=int(mask.sum()),
            threshold=k,
            anchor_position=lead,
            anchor_signal=format(float(scores[mask][j]), ".10f"),
        )
        sign = (
            int(np.sign(float(row["signal"])))
            if panel == "field"
            else int(row["direction"])
        )
        h = 0
        for s, (side, pair) in enumerate(
            zip(("forward", "reverse"), groups, strict=True)
        ):
            keep = [x[:, mask] for x in pair]
            for u, x in enumerate(keep):
                expect = unpack(row[ORDER[2 + 2 * s + u]])[0]
                require(
                    len(x) == expect.n
                    and ((x == 1).sum(1) >= k).sum() == expect.lo
                    and ((x != 0).sum(1) >= k).sum() == expect.hi,
                    "Changed nomination counts",
                )
            out = stratum(panel, key, side, tag, keep, k, bit, sign)
            h += out["missing"]
            yield out
        require(h <= 8, "Unexpected number of completions")
        if i % 50 == 0:
            print("Completed", i, "regions", flush=True)
    require(len(seen) == 319, "Incomplete panels")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=Path, required=True)
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--results", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    emit(
        "within.csv.gz",
        calculate(args.field, args.profiles, args.results),
        args.write,
        args.results,
    )


if __name__ == "__main__":
    main()
