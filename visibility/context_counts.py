"""Describe the denominator of sequence differences and possible lost calls."""

from collections import Counter, defaultdict
from records_io import LIBS, VERSIONS, check, write_csv, OBSERVED


def describe(dual, gaps, out):
    types = defaultdict(Counter)
    by_position = {}
    outcomes = []
    for w in dual:
        for s in w.sites:
            if s.both:
                continue
            version = int(s.available(1))
            native = s.triplets[version]
            other = s.triplets[1 - version]
            changes = [s.pos + i - 1 for i in range(3) if native[i] != other[i]]
            kind = (
                "C_replaced"
                if other[1] != "C"
                else ("G_at_marker" if 0 in changes else "G_away_from_marker")
            )
            by_position[w.k, s.pos] = kind
            types[kind]["positions"] += 1
        for f in w.fragments:
            if f.lib >= 2:
                continue
            for s, c in zip(w.sites, f.calls, strict=True):
                if s.both or not s.available(f.version) or c == "~":
                    continue
                counts = types[by_position[w.k, s.pos]]
                counts["span"] += 1
                counts["read"] += int(c in OBSERVED)
    for g in gaps:
        if g.lib >= 2 or not g.primary_gap or not g.observed:
            continue
        chars = [c for c in g.interior if c != "."]
        for p, c in zip(g.omitted, chars, strict=True):
            category = by_position[g.k, p]
            counter = types[category]
            counter["exposed"] += 1
            counter["protected"] += int(g.protected)
            counter["erased"] += int(g.protected and c == "o")
            counter["unknown"] += int(g.protected and c == "?")
            if g.protected:
                outcomes.append(
                    (
                        g.k,
                        VERSIONS[g.version],
                        LIBS[g.lib],
                        g.fragment,
                        g.left,
                        g.right,
                        p,
                        c,
                        category,
                    )
                )
    write_csv(
        out / "contexts_by_target.csv",
        "category positions in_span usable exposed protected erased unknown",
        (
            (
                key,
                *(
                    c[f]
                    for f in (
                        "positions",
                        "span",
                        "read",
                        "exposed",
                        "protected",
                        "erased",
                        "unknown",
                    )
                ),
            )
            for key, c in sorted(types.items())
        ),
    )
    write_csv(
        out / "protected_targets.csv",
        "locus version library fragment left right target call category",
        outcomes,
    )
    check(
        sum(c["positions"] for c in types.values()) == len(by_position),
        "Bad site count",
    )
