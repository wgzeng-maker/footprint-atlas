"""Compare endpoint events among the same molecules using three coordinate lists."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from projection import MODES, YES, MAYBE, Row, tally, both_libraries
from records_io import write_csv, check, LIBS, VERSIONS

SIGNS = ("B6_higher", "CAST_higher")


def pair_counts(w, *, tight=False, loose=False):
    shared = tuple(s.both if loose else s.shared for s in w.sites)
    pos = tuple(s.pos for s in w.sites)
    groups = defaultdict(lambda: [Counter() for _ in range(4)])
    affected = defaultdict(set)
    for f in w.fragments:
        if f.lib >= 2 or (tight and not f.tight):
            continue
        row = Row(pos, f.calls, shared)
        for i, j in row.pairs():
            outcomes = row.outcomes(i, j)
            c = groups[i, j][2 * f.lib + f.version]
            tally(c, outcomes, f.calls[i] == f.calls[j] == "P")
            if outcomes[0] == YES and outcomes[1] != YES:
                affected[i, j].add(f.id)
    return shared, groups, affected


def population(w, shared):
    """Count the whole search space and the part where a filter could drop native calls."""
    anchors = [i for i, ok in enumerate(shared) if ok]
    parts = Counter()
    for i, j in combinations(anchors, 2):
        if j == i + 1 or all(shared[i + 1 : j]):
            parts["same"] += 1
        elif any(not s.both for s in w.sites[i + 1 : j]):
            parts["loss"] += 1
        else:
            parts["context"] += 1
    check(sum(parts.values()) == comb(len(anchors), 2), "Geometry mismatch")
    return parts


def entries(w, shared, groups, affected):
    for (i, j), counts in sorted(groups.items()):
        inside = [s for h, s in enumerate(w.sites[i + 1 : j], i + 1) if not shared[h]]
        b6 = sum(s.available(0) and not s.both for s in inside)
        cast = sum(s.available(1) and not s.both for s in inside)
        context = len(inside) - b6 - cast
        kind = "loss" if b6 + cast else ("context" if context else "same")
        signs = [both_libraries(counts, m) for m in MODES]
        if kind == "same":
            check(
                len(set(signs)) == 1 and not affected.get((i, j)),
                "Identical grids changed an event",
            )
        if b6 and cast:
            # Every complete native span on either sequence lacks a target on the other.
            check(
                signs[2] not in SIGNS, "A union lower bound must be zero on both sides"
            )
        yield i, j, counts, kind, (b6, cast, context), signs


def analysis(data, out, *, tight=False, loose=False, export=False, prefix=""):
    pairs, counts_table, evidence = [], [], []
    reversals = []
    kinds = ("same", "context", "loss", "all")
    totals = {k: Counter() for k in kinds}
    loci = defaultdict(set)

    def add(k, field, w, n=1):
        if n:
            for key in (k, "all"):
                totals[key][field] += n
                loci[key, field].add(w.k)

    impacted = set()
    for w in data:
        shared, groups, affected = pair_counts(w, tight=tight, loose=loose)
        by_id = {f.id: f for f in w.fragments}
        for (i, j), ids in affected.items():
            impacted.update(ids)
            if export:
                for fid in sorted(ids):
                    frag = by_id[fid]
                    removed = [
                        str(w.sites[h].pos)
                        for h in range(i + 1, j)
                        if not shared[h] and frag.calls[h] == "o"
                    ]
                    evidence.append(
                        (
                            w.k,
                            w.sites[i].pos,
                            w.sites[j].pos,
                            LIBS[frag.lib],
                            VERSIONS[frag.version],
                            fid,
                            "erased" if removed else "withheld",
                            "|".join(removed),
                        )
                    )
        for kind, n in population(w, shared).items():
            add(kind, "possible", w, n)
        for i, j, counts, kind, geom, signs in entries(w, shared, groups, affected):
            add(kind, "with_data", w)
            depth = min(c["n"] for c in counts)
            shift = sum(c["erased"] for c in counts)
            unknown = sum(c["withheld"] for c in counts)
            if shift:
                add(kind, "erased", w)
            if unknown:
                add(kind, "withheld", w)
            if depth >= 3:
                add(kind, "depth3", w)
                if shift:
                    add(kind, "erased_depth3", w)
                a, b, c = signs
                for m, sign in zip(MODES, signs):
                    if sign in SIGNS:
                        add(kind, m, w)
                if a in SIGNS:
                    if tight and b in SIGNS and a != b:
                        for group, counts_here in enumerate(counts):
                            reversals.append(
                                (
                                    w.k,
                                    w.sites[i].pos,
                                    w.sites[j].pos,
                                    LIBS[group // 2],
                                    VERSIONS[group % 2],
                                    counts_here["n"],
                                    counts_here["shared", YES],
                                    counts_here["native", YES],
                                    counts_here["shared", MAYBE],
                                    counts_here["native", MAYBE],
                                )
                            )
                    # A missing target allows zero as the lower bound of a run
                    # on that version. This can preclude a direction by design.
                    b6, cast, _ = geom
                    if b6 and cast:
                        add(kind, "both_incomplete", w)
                    elif (a == "CAST_higher" and b6) or (a == "B6_higher" and cast):
                        add(kind, "leading_incomplete", w)
                        check(
                            c != a,
                            "A missing target cannot support a strictly positive lower bound",
                        )
                    else:
                        add(kind, "direction_possible", w)
                    for m, sign in zip(MODES[1:], signs[1:]):
                        key = (
                            "kept"
                            if sign == a
                            else ("opposite" if sign in SIGNS else "lost")
                        )
                        add(kind, m + "_" + key, w)
                    if shift:
                        add(kind, "shared_with_erasure", w)
                    if b == a == c:
                        add(kind, "all_three", w)
                if depth >= 5 and a in SIGNS:
                    add(kind, "shared_depth5", w)
                    if a == b == c:
                        add(kind, "all_three_depth5", w)
            if export:
                key = (w.k, w.sites[i].pos, w.sites[j].pos)
                pairs.append((*key, kind, *geom, depth, shift, unknown, *signs))
                for n, g in enumerate(counts):
                    counts_table.append(
                        (
                            *key,
                            LIBS[n // 2],
                            VERSIONS[n % 2],
                            g["n"],
                            g["protected"],
                            *(
                                v
                                for m in MODES
                                for v in (g[m, YES], g[m, YES] + g[m, MAYBE])
                            ),
                            g["erased"],
                            g["withheld"],
                        )
                    )
    if export:
        write_csv(
            out / (prefix + "loss_evidence.csv"),
            "locus left right library version fragment result accessible_removed",
            evidence,
        )
        write_csv(
            out / (prefix + "pairs.csv.gz"),
            "locus left right type B6_only CAST_only changed_context min_n erased withheld shared native union",
            pairs,
        )
        write_csv(
            out / (prefix + "denominators.csv.gz"),
            "locus left right library version n protected shared_min shared_max "
            "native_min native_max union_min union_max erased withheld",
            counts_table,
        )
    if tight and prefix:
        write_csv(
            out / (prefix + "tight_reversals.csv"),
            "locus left right library version n shared native shared_unknown native_unknown",
            reversals,
        )
    return totals, loci, impacted


def analyze(data, out, *, expanded=False):
    prefix = "dual_" if expanded else ""
    table = []
    fields = (
        "possible with_data erased withheld depth3 erased_depth3 shared native union "
        "shared_with_erasure native_kept native_lost native_opposite union_kept union_lost union_opposite "
        "all_three shared_depth5 all_three_depth5 both_incomplete leading_incomplete direction_possible"
    ).split()
    for name, tight, loose in (
        ("primary", False, expanded),
        ("tight", True, expanded),
        (
            "identical_triplet" if expanded else "both_contexts_eligible",
            False,
            not expanded,
        ),
    ):
        totals, loci, _ = analysis(
            data, out, tight=tight, loose=loose, export=name == "primary", prefix=prefix
        )
        for k, c in totals.items():
            for kind in ("native", "union"):
                check(
                    sum(
                        c[kind + "_" + action]
                        for action in ("kept", "lost", "opposite")
                    )
                    == c["shared"],
                    "Unaccounted pair",
                )
            table.append((name, k, *(c[field] for field in fields)))
            table.append(
                (name + "_loci", k, *(len(loci[k, field]) for field in fields))
            )
    write_csv(
        out / (prefix + "comparisons.csv"), "subset type " + " ".join(fields), table
    )
