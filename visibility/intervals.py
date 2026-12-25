"""Count lost measurements between consecutive shared positions.

Intervals are localized first. All read totals deduplicate fragment identifiers.
"""

from __future__ import annotations
from collections import Counter, defaultdict
from dataclasses import dataclass

from records_io import LIBS, VERSIONS, OBSERVED, check, write_csv
from projection import Row


@dataclass(frozen=True)
class Gap:
    k: int
    version: int
    left: int
    right: int
    lib: int
    fragment: int
    tight: bool
    complete: bool
    omitted: tuple[int, ...]
    absent: tuple[int, ...]
    context: tuple[int, ...]
    ends: str
    interior: str
    lost: tuple[int, ...]
    lengths: tuple[float, float] | None

    @property
    def key(self):
        return self.k, self.version, self.left, self.right

    @property
    def observed(self):
        return all(c in OBSERVED for c in self.ends)

    @property
    def protected(self):
        return self.ends == "PP"

    @property
    def erased(self):
        return self.protected and bool(self.lost)

    @property
    def unclear(self):
        return self.protected and not self.lost and "?" in self.interior

    @property
    def primary_gap(self):
        return bool(self.omitted) and not self.context


def core_read(w, f):
    return all(c in OBSERVED for s, c in zip(w.sites, f.calls, strict=True) if s.core)


def find_gaps(w, loose=False):
    sites = w.sites
    shared = tuple(s.both if loose else s.shared for s in sites)
    pos = tuple(s.pos for s in sites)
    for f in w.fragments:
        row = Row(pos, f.calls, shared)
        for i, j in row.gaps():
            inner = sites[i + 1 : j]
            omitted = tuple(
                s.pos for s in inner if not s.both and s.available(f.version)
            )
            absent = tuple(s.pos for s in inner if not s.available(f.version))
            context = tuple(s.pos for s in inner if s.both)
            ends = f.calls[i] + f.calls[j]
            lost = row.lost_sites(i, j)
            lengths = row.bracketed_lengths(i, j) if ends == "PP" and lost else None
            yield Gap(
                w.k,
                f.version,
                pos[i],
                pos[j],
                f.lib,
                f.id,
                f.tight,
                core_read(w, f),
                omitted,
                absent,
                context,
                ends,
                f.calls[i + 1 : j],
                lost,
                lengths,
            )


def key_counts(gaps):
    by = defaultdict(lambda: [Counter() for _ in LIBS])
    for g in gaps:
        if not g.primary_gap or not g.observed:
            continue
        c = by[g.key][g.lib]
        c["exposed"] += 1
        c["protected"] += int(g.protected)
        c["erased"] += int(g.erased)
        c["tight_erased"] += int(g.erased and g.tight)
    return by


def rank_examples(gaps):
    # Select by evidence in the two primary libraries only. The shorter libraries
    # must never influence what is shown or its ordering.
    evidence = key_counts(g for g in gaps if g.lib < 2)

    def score(key):
        a, b = [v["erased"] for v in evidence[key][:2]]
        return -min(a, b), -a - b, key

    return sorted(
        (key for key, v in evidence.items() if any(c["erased"] for c in v)), key=score
    )


def pack(values):
    return "|".join(map(str, values))


def statrow(name, fragments, gaps):
    ids = {f.id for f in fragments}
    relevant = [g for g in gaps if g.fragment in ids]
    obs = [g for g in relevant if g.observed]
    lost = [g for g in obs if g.erased]
    by = defaultdict(set)
    for g in lost:
        by[g.key].add(g.lib)

    def count(items):
        return len({g.fragment for g in items})

    return (
        name,
        len(ids),
        count(relevant),
        count(obs),
        count(g for g in obs if g.protected),
        count(lost),
        count(g for g in obs if g.unclear),
        count(g for g in obs if g.protected and "?" in g.interior),
        len(obs),
        sum(g.protected for g in obs),
        len(lost),
        len({g.k for g in obs}),
        len({g.k for g in obs if g.protected}),
        len({g.k for g in lost}),
        len(by),
        sum(len(x) >= 2 for x in by.values()),
        count(g for g in lost if g.lengths is not None),
        *(
            count(
                g for g in lost if g.lengths is not None and min(g.lengths) >= threshold
            )
            for threshold in (60, 70, 80)
        ),
    )


def analyze(data, out, *, expanded=False):
    prefix = "dual_" if expanded else ""
    gaps = [g for w in data for g in find_gaps(w)]
    loose = [g for w in data for g in find_gaps(w, True)]
    fragments = [f for w in data for f in w.fragments]
    primary = [f for f in fragments if f.lib < 2]
    other = [f for f in fragments if f.lib >= 2]
    complete = {f.id for w in data for f in w.fragments if core_read(w, f)}
    check(all(f.id in complete for f in primary), "Four-site selection changed")
    main = loose if expanded else gaps
    clean = [g for g in main if g.primary_gap]
    stats = []

    def add(name, cohort, items=clean):
        stats.append(statrow(name, cohort, items))

    add("primary", primary)
    add("tight", [f for f in primary if f.tight])
    add("no_mismatch", [f for f in primary if f.errors == 0])
    for lib, label in enumerate(LIBS):
        fs = [f for f in fragments if f.lib == lib]
        add(label + "_complete", [f for f in fs if f.id in complete])
        if lib >= 2:
            add(label + "_extended", fs)
    for v, name in enumerate(VERSIONS):
        add(name, [f for f in primary if f.version == v])
    add("one_omitted", primary, [g for g in clean if len(g.omitted) == 1])
    add("multiple_omitted", primary, [g for g in clean if len(g.omitted) > 1])
    if expanded:
        add("identical_triplet", primary, [g for g in gaps if g.primary_gap])
    else:
        add("both_contexts_eligible", primary, [g for g in loose if g.primary_gap])
    add(
        "context_filter_only",
        primary,
        [g for g in gaps if not g.omitted and g.context and not g.absent],
    )
    add("all_native_omissions", primary, [g for g in gaps if g.omitted or g.context])
    add("short_complete", [f for f in other if f.id in complete])
    add("short_extra", [f for f in other if f.id not in complete])
    add("short_extended", other)
    examples = rank_examples(clean)
    if examples:
        for name, keys in [("example", examples[:1]), ("any_primary_hit", examples)]:
            match = [g for g in clean if g.key in keys]
            add("primary_" + name, primary, match)
            add("short_complete_" + name, [f for f in other if f.id in complete], match)
            add("short_extended_" + name, other, match)
    write_csv(
        out / (prefix + "fragments.csv"),
        "subset total span exposed protected erased unresolved any_interior_missing exposed_intervals "
        "protected_intervals erased_intervals exposed_loci protected_loci erased_loci erased_keys repeated_keys "
        "bracketed long60 long70 long80",
        stats,
    )
    write_csv(
        out / (prefix + "intervals.csv"),
        "locus version left right library fragment tight complete primary_gap ends interior omitted absent changed_context "
        "accessible_removed erased unresolved left_bp right_bp",
        (
            (
                *((g.k, VERSIONS[g.version], g.left, g.right, LIBS[g.lib], g.fragment)),
                int(g.tight),
                int(g.complete),
                int(g.primary_gap),
                g.ends,
                g.interior,
                pack(g.omitted),
                pack(g.absent),
                pack(g.context),
                pack(g.lost),
                int(g.erased),
                int(g.unclear),
                *(g.lengths or ("", "")),
            )
            for g in main
        ),
    )
    counts = key_counts(clean)
    write_csv(
        out / (prefix + "local.csv"),
        "locus version left right library exposed protected erased tight_erased",
        (
            (
                k,
                VERSIONS[v],
                a,
                b,
                LIBS[lib],
                c["exposed"],
                c["protected"],
                c["erased"],
                c["tight_erased"],
            )
            for (k, v, a, b), groups in sorted(counts.items())
            for lib, c in enumerate(groups)
        ),
    )
    return main
