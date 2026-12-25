"""Screen every observed pair and separate library selection from evaluation."""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

from conditional import Test, condition, repeated, combine, critical, detection

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "visibility"))
from records_io import LIBS, OBSERVED, load, check, write_csv  # noqa: E402

ALPHA = Fraction(1, 20)
PAIRS = ROOT / "results"


@dataclass(frozen=True)
class Spec:
    key: str
    sites: str = "same"
    depth: int = 3
    train: int = 0
    tight: bool = False


SETTINGS = (
    Spec("primary"),
    Spec("reverse", train=1),
    Spec("four", sites="four"),
    Spec("both", sites="both"),
    Spec("no_GCG", sites="no_GCG"),
    Spec("tight", tight=True),
    Spec("five", depth=5),
)


def allowed(site, rule):
    if rule == "four":
        return site.core
    if rule == "both":
        return site.both
    if rule == "same":
        return site.shared
    if rule == "no_GCG":
        return site.shared and site.triplets[0] != "GCG"
    raise ValueError("Unknown site filter")


def count_pairs(region, spec):
    """Use the same fragments at both ends within each pair. Sum tables, never links."""
    sites = [i for i, s in enumerate(region.sites) if allowed(s, spec.sites)]
    groups = defaultdict(lambda: [0] * 16)
    total = 0
    for f in region.fragments:
        if f.lib >= 2 or (spec.tight and not f.tight):
            continue
        total += 1
        offset = 8 * f.lib + 4 * f.version
        called = [(i, int(f.calls[i] == "P")) for i in sites if f.calls[i] in OBSERVED]
        for (a, x), (b, y) in combinations(called, 2):
            groups[a, b][offset + x * 2 + y] += 1
    return sites, groups, total


def separate(row, lib):
    start = lib * 8
    return tuple(row[start : start + 4]), tuple(row[start + 4 : start + 8])


@dataclass(frozen=True)
class Choice:
    left: int
    right: int
    training: Test

    @property
    def sign(self):
        return self.training.direction

    @property
    def order(self):
        return self.training.tail(self.sign), self.left, self.right


def choose(candidates):
    """Accept a stream of discovery tables only. Ties break by the coordinate pair."""
    return min((c for c in candidates if c.sign), key=lambda c: c.order, default=None)


def num(value):
    return f"{float(value):.11g}"


def format_test(t):
    return [
        int(t.variable),
        t.low,
        t.low + len(t.coefficient) - 1,
        num(t.expected),
        num(t.excess),
        num(t.tail(1)),
        num(t.tail(-1)),
    ]


def group_test(validations):
    exact = combine(validations)
    return [
        len(validations),
        sum(int(test.variable) for test, _ in validations),
        sum(int(test.direction == sign) for test, sign in validations),
        sum(int(test.direction == -sign) for test, sign in validations),
        exact.index,
        num(exact.expected),
        num(exact.excess),
        critical(exact),
        len(exact.coefficient) - 1,
        num(exact.tail(1)),
        num(detection(exact, 1)),
        num(detection(exact, 2)),
        num(detection(exact, 4)),
    ], exact


def describe(data, spec):
    by_locus, choices, held, evidence, scan = [], [], [], [], []
    any_discovery = set()
    any_both = set()
    stats = Counter()
    cases = []
    for locus in data:
        sites, tables, total = count_pairs(locus, spec)
        stats.update(
            rows=total, sites=len(sites), possible=comb(len(sites), 2), seen=len(tables)
        )
        # Eligibility uses counts of co-observed endpoints only, never the values at them.
        usable = {
            k: v
            for k, v in tables.items()
            if min(sum(v[i : i + 4]) for i in range(0, 16, 4)) >= spec.depth
        }
        train = {k: condition(*separate(v, spec.train)) for k, v in usable.items()}
        choice = choose(Choice(*k, t) for k, t in train.items())
        if choice:
            any_discovery.add(locus.k)
            k = (choice.left, choice.right)
            confirm = condition(*separate(usable[k], 1 - spec.train))
            held.append((confirm, choice.sign))
            choices.append(
                [
                    spec.key,
                    locus.k,
                    locus.sites[k[0]].pos,
                    locus.sites[k[1]].pos,
                    LIBS[spec.train],
                    choice.sign,
                    num(choice.order[0]),
                    int(confirm.variable),
                    num(confirm.excess * choice.sign),
                    num(confirm.tail(choice.sign)),
                ]
            )
        # A second purpose is to audit every candidate, including pairs for which the
        # single-site counts force all possible arrangements.
        local = Counter()
        for (i, j), row in sorted(usable.items()):
            a, b = (condition(*separate(row, lib)) for lib in range(2))
            variable = a.variable and b.variable
            same = a.direction != 0 and a.direction == b.direction
            p, limit = repeated(a, b), repeated(a, b, True)
            if variable:
                any_both.add(locus.k)
            local.update(
                eligible=1,
                informative=int(variable),
                agreement=int(same),
                possible_nominal=int(limit <= ALPHA),
                nominal=int(p <= ALPHA),
            )
            cases.append((locus.k, p, limit))
            if spec.key == "primary":
                evidence.append(
                    [
                        locus.k,
                        locus.sites[i].pos,
                        locus.sites[j].pos,
                        *row,
                        *format_test(a),
                        *format_test(b),
                        num(p),
                        num(limit),
                    ]
                )
        stats.update(local)
        by_locus.append(
            [
                spec.key,
                locus.k,
                locus.chrom,
                locus.tag0,
                total,
                len(sites),
                comb(len(sites), 2),
                len(tables),
                local["eligible"],
                local["informative"],
                local["agreement"],
                local["possible_nominal"],
                local["nominal"],
            ]
        )
    n = stats["eligible"]
    threshold = ALPHA / max(n, 1)
    for k, p, limit in cases:
        stats.update(
            possible_family=int(limit <= threshold), family=int(p <= threshold)
        )
    best = min((v[1] for v in cases), default=Fraction(1))
    attainable = min((v[2] for v in cases), default=Fraction(1))
    validation, law = group_test(held)
    columns = "rows sites possible seen eligible informative agreement possible_nominal nominal possible_family family"
    scan.append(
        [
            spec.key,
            LIBS[spec.train],
            spec.depth,
            *[stats[k] for k in columns.split()],
            len(any_both),
            num(best),
            num(attainable),
            num(threshold),
            *validation,
        ]
    )
    check(len(any_discovery) == len(held), "Region contributions are not unique")
    return scan, by_locus, choices, evidence, law


SUMMARY = (
    "rule train min_depth rows sites possible seen eligible informative agreement "
    "possible_nominal nominal possible_family family informative_loci smallest_p "
    "attainable threshold selected variable_validation agree disagree statistic expected excess "
    "critical maximum tail size power2 power4"
)
LOCI = (
    "rule locus chr tag0 fragments sites possible seen eligible informative agreement "
    "possible_nominal nominal"
)
CHOSEN = "rule locus left right train direction training_p variable_validation signed_excess validation_p"
CELLS = [
    f"{lib}_{version}_{k}"
    for lib in LIBS[:2]
    for version in ["B6", "CAST"]
    for k in ("oo", "oP", "Po", "PP")
]
PSTAT = [
    f"{lib}_{term}"
    for lib in LIBS[:2]
    for term in (
        "variable",
        "low",
        "high",
        "expected",
        "excess",
        "positive_tail",
        "negative_tail",
    )
]
DETAIL = "locus left right " + " ".join(CELLS + PSTAT) + " repeated attainable"


def ensure_separate(data):
    ids = [f.id for loc in data for f in loc.fragments if f.lib < 2]
    check(len(ids) == len(set(ids)), "A fragment may contribute at most one locus")
    for a, b in combinations(data, 2):
        check(
            a.chrom != b.chrom or abs(a.tag0 - b.tag0) >= 2048, "Selected loci overlap"
        )


def analyze(dest):
    data = load(rule="dual")
    ensure_separate(data)
    summary, locs, selected = [], [], []
    for spec in SETTINGS:
        out, regions, choices, pairs, law = describe(data, spec)
        summary.extend(out)
        locs.extend(regions)
        selected.extend(choices)
        if spec.key == "primary":
            write_csv(dest / "pairs.csv.gz", DETAIL, pairs)
            write_csv(
                dest / "aggregate.csv",
                "statistic weight observed",
                ((k, w, int(k == law.index)) for k, w in enumerate(law.coefficient)),
            )
    write_csv(dest / "summary.csv", SUMMARY, summary)
    write_csv(dest / "loci.csv", LOCI, locs)
    write_csv(dest / "selected.csv", CHOSEN, selected)


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True, help="New output directory")
    arg = ap.parse_args()
    arg.out.mkdir(parents=True, exist_ok=False)
    analyze(arg.out)
