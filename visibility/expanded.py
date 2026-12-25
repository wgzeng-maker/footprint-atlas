"""Paired comparison of GCH-only and GpC-or-CpG eligibility on the same fragments."""

from collections import Counter, defaultdict
from projection import Row, YES, NO, MAYBE
from records_io import restrict, LIBS, VERSIONS, check, write_csv, OBSERVED
from intervals import statrow, find_gaps, core_read, pack


def follow(original_gaps, data, new_gaps, out):
    """Keep the original flanking positions when adding information, then check new neighbors."""
    lookup = {f.id: (w, f) for w in data for f in w.fragments}
    new = defaultdict(set)
    for g in new_gaps:
        if g.primary_gap and g.erased:
            new[g.fragment].update(g.lost)
    rows = []
    for g in original_gaps:
        if g.lib >= 2 or not g.primary_gap or not g.erased:
            continue
        w, f = lookup[g.fragment]
        pos = tuple(s.pos for s in w.sites)
        common = tuple(s.both for s in w.sites)
        i, j = pos.index(g.left), pos.index(g.right)
        row = Row(pos, f.calls, common)
        shared, native, _ = row.outcomes(i, j)
        check(native == NO, "Original observation did not survive expansion")
        retained = [pos[h] for h in range(i + 1, j) if common[h] and f.calls[h] == "o"]
        if set(g.lost).intersection(retained):
            reason = "now_shared"
        elif retained:
            reason = "other_accessible"
        elif shared == MAYBE:
            reason = "uncertain"
        else:
            check(shared == YES, "Wrong outcome for expanded shared list")
            reason = "still_hidden"
        adjacent = int(bool(set(g.lost) & new[g.fragment]))
        rows.append(
            (
                g.k,
                VERSIONS[g.version],
                LIBS[g.lib],
                g.fragment,
                g.left,
                g.right,
                pack(g.lost),
                reason,
                pack(retained),
                adjacent,
            )
        )
    write_csv(
        out / "follow.csv",
        "locus version library fragment left right originally_lost same_span shared_accessible still_local",
        rows,
    )


def summary(data, gaps, rule):
    primary = [f for w in data for f in w.fragments if f.lib < 2]
    short = [f for w in data for f in w.fragments if f.lib >= 2 and core_read(w, f)]
    total = Counter()
    for w in data:
        for s in w.sites:
            total["shared_positions"] += int(s.both)
            total["different_positions"] += int(not s.both)
        for f in w.fragments:
            if f.lib >= 2:
                continue
            for s, c in zip(w.sites, f.calls, strict=True):
                if c in OBSERVED:
                    key = (
                        "same_context"
                        if s.shared
                        else ("different_context" if s.both else "unique")
                    )
                    total[key] += 1
    clean = [g for g in gaps if g.primary_gap]
    row = statrow(rule, primary, clean)
    extra = statrow(rule, short, clean)
    return (
        *row[:7],
        row[13],
        row[15],
        row[16],
        row[18],
        *extra[4:7],
        *(
            total[k]
            for k in (
                "same_context",
                "different_context",
                "unique",
                "shared_positions",
                "different_positions",
            )
        ),
    )


def analyze(original, dual, out, original_gaps, expanded_gaps):
    check(restrict(dual, "gch") == original, "GCH results not nested in full grid")
    other = restrict(dual, "no_gcg")
    profiles = [
        (original, original_gaps, "original_GCH"),
        (original, [g for w in original for g in find_gaps(w, True)], "any_GCH"),
        (dual, expanded_gaps, "both_enzymes"),
        (dual, [g for w in dual for g in find_gaps(w)], "both_identical_triplets"),
        (other, [g for w in other for g in find_gaps(w, True)], "exclude_GCG"),
    ]
    write_csv(
        out / "eligibility.csv",
        "rule total span exposed protected erased unresolved erased_loci repeated_keys "
        "bracketed long70 short_protected short_erased short_unresolved same_context_calls "
        "different_context_calls version_only_calls common_positions version_only_positions",
        (summary(*item) for item in profiles),
    )
    follow(original_gaps, dual, expanded_gaps, out)
    events = []
    for w in dual:
        by_pos = {s.pos: s for s in w.sites}
        for g in find_gaps(w, True):
            if not g.erased or not g.primary_gap:
                continue
            for p in g.lost:
                site = by_pos[p]
                native = site.triplets[g.version]
                other = site.triplets[1 - g.version]
                changes = [p + i - 1 for i in range(3) if native[i] != other[i]]
                events.append(
                    (
                        w.k,
                        VERSIONS[g.version],
                        LIBS[g.lib],
                        g.fragment,
                        g.left,
                        g.right,
                        p,
                        native,
                        other,
                        pack(changes),
                        int(other[1] == "C"),
                        int(0 in changes),
                        int(g.tight),
                    )
                )
    write_csv(
        out / "lost_contexts.csv",
        "locus version library fragment left right omitted native_triplet other_triplet "
        "different_bases C_on_both involves_marker tight",
        events,
    )
