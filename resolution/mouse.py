"""Exact test resolution at all shared positions, pairs and triples in hybrid mice."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from math import comb
from pathlib import Path
from itertools import product

import numpy as np
from activation.tables import table
from footprint_atlas import triples as tr, resolution as test
from footprint_atlas.core import check
from visibility import records_io as records

OUT = Path(__file__).resolve().with_name("results")
STUDIES = (("gch", False), ("dual", False), ("no_gcg", False), ("gch", True))
LIBS = (*records.LIBS[:2], "pooled")
COLUMNS = (
    "choices",
    "called",
    "depth",
    "depth05",
    "depth742",
    "depth_family",
    "variable",
    "allowed05",
    "allowed742",
    "allowed_family",
    "actual_family",
)
BANDS = ("all", "spaced", "four")


def inputs(rule):
    root = records.ROOT
    prefix = "" if rule == "gch" else "dual_"
    named = dict(
        (row.split()[1], row.split()[0])
        for row in (root / "contents.sha256").read_text(encoding="ascii").splitlines()
        if row.strip()
    )
    for stem in ("sites", "fragments"):
        file = "inputs/" + prefix + stem + ".csv.gz"
        check(
            sha256(gzip.decompress((root / file).read_bytes())).hexdigest()
            == named[file],
            "Unexpected input grid",
        )
    loci = records.load(rule=rule)
    check(len(loci) == 66, "Hybrid regions")
    return loci


def data(w, tight):
    use = [i for i, s in enumerate(w.sites) if s.shared]
    positions = np.array([w.sites[i].pos for i in use], int)
    core = np.array([w.sites[i].core for i in use], bool)
    masks = np.zeros((2, 2, len(use), 2), dtype=np.uint64)
    for j, k in product(range(2), repeat=2):
        rows = [
            r
            for r in w.fragments
            if r.lib == j and r.version == k and (r.tight or not tight)
        ]
        check(len(rows) <= 64, "Need at most one 64-bit word per group")
        for h, row in enumerate(rows):
            for i, site in enumerate(use):
                v = row.calls[site]
                if v in "oP":
                    masks[j, k, i, int(v == "P")] |= np.uint64(1 << h)
    check(core.sum() == 4, "Need four controls")
    return positions, core, masks


def indices(d, width):
    if d == 1:
        yield np.arange(width)[None, :]
    elif d == 2:
        yield np.array(np.triu_indices(width, 1))
    else:
        yield from tr.indices(width)


def depth_table(d, cut):
    # Saturate each factor at the most demanding threshold before multiplying.
    check(cut**2 < 2**63, "Threshold product too large")
    return np.array(
        [[min(cut, test.denominator(d, i, j)) for j in range(65)] for i in range(65)],
        np.int64,
    )


def block(masks, idx, d, sizes):
    seen = np.bitwise_or(masks[..., 0], masks[..., 1])
    union = seen[:, :, idx[0]]
    for t in idx[1:]:
        union &= seen[:, :, t]
    n = np.bitwise_count(union)
    mins = n.min(1)
    live = np.flatnonzero((mins >= test.donors(d)).any(0))
    vals = np.zeros((2, 2, len(live), 1 << d), np.uint8)
    if len(live):
        a = idx[:, live]
        pick = np.stack([masks[:, :, col, :] for col in a], axis=0)
        for j, word in enumerate(product((0, 1), repeat=d)):
            z = pick[0, ..., word[0]].copy()
            for i, b in enumerate(word[1:], 1):
                z &= pick[i, ..., b]
            vals[..., j] = np.bitwise_count(z)
        check(
            np.array_equal(vals.sum(-1), n[:, :, live]), "Complete-case counts changed"
        )
    positive = np.array(test.signs(d)) > 0
    up = np.where(positive, vals[:, 0], vals[:, 1]).min(axis=2) > 0
    down = np.where(positive, vals[:, 1], vals[:, 0]).min(axis=2) > 0
    variable = up | down
    floor = sizes[n[:, 0], n[:, 1]]
    return mins, live, vals, variable, floor


class Count:
    def __init__(self):
        self.metrics = Counter()
        self.endpoint = Fraction(1)
        self.actual = Fraction(1)

    def update(self, z):
        self.metrics.update(z.metrics)
        self.endpoint = min(self.endpoint, z.endpoint)
        self.actual = min(self.actual, z.actual)

    def record(self):
        return {
            **{k: self.metrics[k] for k in COLUMNS},
            "best": format(float(self.endpoint), ".12g"),
            "observed": format(float(self.actual), ".12g"),
        }


def paired_count(x, dirs):
    return [(tuple(x[j, 0].tolist()), tuple(x[j, 1].tolist())) for j in dirs]


def region(w, tight, d, sizes, cut):
    pos, control, masks = data(w, tight)
    bands = BANDS if d == 3 else BANDS[:1]
    out = {(lib, b): Count() for lib in LIBS for b in bands}
    for idx in indices(d, len(pos)):
        filters = {"all": np.ones(idx.shape[1], dtype=bool)}
        if d == 3:
            filters.update(
                spaced=(np.diff(pos[idx], axis=0) >= 50).all(0),
                four=control[idx].all(0),
            )
        mins, live, vals, variable, floor = block(masks, idx, d, sizes)
        for j, lib in enumerate(LIBS):
            dirs = [j] if j < 2 else [0, 1]
            opportunity = mins[dirs].max(0)
            den = floor[dirs].prod(0)
            usable = variable[dirs].any(0)
            chosen = np.flatnonzero(usable)
            for band, keep in filters.items():
                metrics = out[lib, band].metrics
                metrics["choices"] += int(keep.sum())
                metrics["called"] += int((keep & (opportunity > 0)).sum())
                metrics["depth"] += int((keep & (opportunity >= test.donors(d))).sum())
                for key, level in zip(
                    ("depth05", "depth742", "depth_family"),
                    (20, 14840, cut),
                    strict=True,
                ):
                    metrics[key] += int((keep & (den >= level)).sum())
            for req in chosen:
                s = test.analyze(paired_count(vals[:, :, req], dirs))
                check(s.possible > 1, "Margin discrepancy")
                p = s.distribution.minimum
                obs = min(s.distribution.tail(1), s.distribution.tail(-1))
                for band, keep in filters.items():
                    if not keep[live[req]]:
                        continue
                    v = out[lib, band]
                    v.endpoint = min(v.endpoint, p)
                    v.actual = min(v.actual, obs)
                    v.metrics["variable"] += 1
                    for key, level in zip(
                        ("allowed05", "allowed742", "allowed_family"),
                        (20, 14840, cut),
                        strict=True,
                    ):
                        v.metrics[key] += int(p.numerator * level <= p.denominator)
                    v.metrics["actual_family"] += int(
                        obs.numerator * cut <= obs.denominator
                    )
    for lib in LIBS:
        check(
            out[lib, "all"].metrics["choices"] == comb(len(pos), d), "Incomplete grid"
        )
        if d == 3:
            check(out[lib, "four"].metrics["choices"] == 4, "Control triples")
            if not tight:
                check(
                    out[lib, "four"].metrics["variable"] == 0, "Earlier result differs"
                )
    return out


def run(rule, tight):
    label = "strict" if tight else rule
    grids = inputs(rule)
    family = sum(
        comb(sum(t.shared for t in w.sites), d) for w in grids for d in (1, 2, 3)
    )
    level = max(14840, 40 * family)
    total = defaultdict(Count)
    details = []
    for d in (1, 2, 3):
        sizes = depth_table(d, level)
        for w in grids:
            summary = region(w, tight, d, sizes, 40 * family)
            for (lib, b), result in summary.items():
                total[d, lib, b].update(result)
                details.append(
                    dict(
                        grid=label,
                        library=lib,
                        locus=w.k,
                        order=d,
                        band=b,
                        **result.record(),
                    )
                )
    rows = []
    for (d, lib, b), r in total.items():
        rows.append(
            dict(grid=label, library=lib, family=family, order=d, band=b, **r.record())
        )
        if lib == "pooled":
            print(f"{label} order {d} {b}   {r.record()}", flush=True)
    return rows, details


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = []
    details = []
    for rule, tight in STUDIES:
        out, part = run(rule, tight)
        rows.extend(out)
        details.extend(part)
    table("mouse", rows, args.write, OUT)
    table("mouse_regions", details, args.write, OUT)


if __name__ == "__main__":
    main()
