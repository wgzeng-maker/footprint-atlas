"""Separate sequence eligibility, observed marks and annotation uncertainty."""

import numpy as np

from .core import LABELS, MIN_COUNT, cells, check, classify, covered
from .design import grid
from .compatibility import histogram, limits


def tracks(p, calls, start, stop, width):
    """Run-length encode start ranges with the same measurement opportunities.

    [a,b) covers every footprint START in the range. The number of targets,
    rows with zero calls and rows with one call are constant over that range.
    """
    n = len(calls)
    starts = np.arange(start, stop - width + 1)
    if not len(starts):
        return np.empty((0, 5), dtype=int)
    i = np.searchsorted(p, starts)
    j = np.searchsorted(p, starts + width)
    count = j - i
    if not n or (calls >= 0).all():
        zero = n * (count == 0)
        single = n * (count == 1)
    else:
        # Only evaluate distinct pairs of slice boundaries. Repeated gaps
        # cost one operation regardless of their width.
        change = np.r_[True, (np.diff(i) != 0) | (np.diff(j) != 0)]
        index = np.cumsum(change) - 1
        zero = np.zeros(int(change.sum()), int)
        single = zero.copy()
        a, b = i[change], j[change]
        for k in range(0, n, 256):
            known = calls[k : k + 256] >= 0
            cumulative = np.zeros((len(known), len(p) + 1), dtype=np.int64)
            np.cumsum(known, axis=1, out=cumulative[:, 1:])
            num = cumulative[:, b] - cumulative[:, a]
            zero += (num == 0).sum(0)
            single += (num == 1).sum(0)
        zero, single = zero[index], single[index]
    status = np.column_stack((count, zero, single))
    at = np.r_[0, np.flatnonzero((np.diff(status, axis=0) != 0).any(axis=1)) + 1]
    return np.column_stack(
        (starts[at], np.r_[starts[at[1:]], starts[-1] + 1], status[at])
    )


def opportunities(p, calls, start, stop, width):
    """Complete geometry plus the distribution of missing readings, by molecule."""
    check(width >= 1 and stop > start, "Use a positive width and window")
    zero, one, many = map(int, covered(p, start, stop, width))
    runs = tracks(p, calls, start, stop, width)
    length = runs[:, 1] - runs[:, 0]
    check(
        int(length.sum()) == zero + one + many
        and int(length[runs[:, 2] == 0].sum()) == zero
        and int(length[runs[:, 2] == 1].sum()) == one,
        "Inconsistent footprint opportunities",
    )
    unread, single = map(int, length @ runs[:, 3:5])
    return dict(
        width=width,
        placements=zero + one + many,
        zero=zero,
        one=one,
        multiple=many,
        rows=len(calls),
        unread=unread,
        single=single,
        several=len(calls) * (zero + one + many) - unread - single,
        # On a complete grid the viewer reconstructs the track from site coordinates.
        runs=runs.tolist() if len(calls) and (calls < 0).any() else [],
    )


def longest(p, start, stop):
    boundaries = np.r_[start - 1, p, stop]
    gap = np.diff(boundaries) - 1
    k = int(gap.argmax())
    return dict(
        gap=int(gap[k]),
        gap_start=int(boundaries[k] + 1),
        gap_stop=int(boundaries[k + 1]),
    )


def span(p, calls, start, stop):
    take = (p >= start) & (p < stop)
    c = calls[:, take]
    sites = int(take.sum())
    n = (c >= 0).sum(1)
    category = (
        "no_target"
        if not sites
        else "no_rows"
        if not len(c)
        else "no_calls"
        if not n.any()
        else "one_at_most"
        if n.max() == 1
        else "multiple_possible"
    )
    return dict(
        start=start,
        stop=stop,
        targets=sites,
        rows=len(c),
        unread=int((n == 0).sum()),
        single=int((n == 1).sum()),
        several=int((n >= 2).sum()),
        protected=int((c == 1).sum()),
        readings=int(n.sum()),
        status=category,
        **longest(p[take], start, stop),
    )


def evidence(w, tag, matrices, cfg, stage):
    """Per-position ledger, sliding widths and optional named spans."""
    g = grid(w, tag, cfg)
    h = grid(w, tag, cfg, groups=True)
    pos = [w.positions[t] for t in ("WT", tag)]
    eligible = set(g.retained) if not g.blocked else set()
    grouped = set(h.retained) if not h.blocked else set()
    radius, center = cfg.radius, w.center
    sites = {}
    coverage = []
    named = []
    for part, p, x in zip(("wt", "alt"), pos, matrices, strict=True):
        n = len(x)
        totals = (x >= 0).sum(0)
        protected = (x == 1).sum(0)
        for i, coord in enumerate(p):
            at = int(coord)
            if at not in sites:
                inside = center - radius <= at < center + radius
                zone = ("left" if at < center else "right") if inside else "outside"
                sites[at] = dict(
                    position=at,
                    zone=zone,
                    wt=None,
                    alt=None,
                    pair_grid=at in eligible,
                    group_grid=at in grouped,
                    edge_unknown=at in w.uncertain,
                )
            sites[at][part] = [int(protected[i]), int(totals[i]), n]
        gap = longest(p, w.start, w.stop)
        for width in (15, 30, 50, 147):
            coverage.append(
                dict(
                    version=part,
                    stage=stage,
                    **gap,
                    **opportunities(p, x, w.start, w.stop, width),
                )
            )
        for label, (a, b) in sorted(w.regions.items()):
            named.append(
                dict(version=part, stage=stage, label=label, **span(p, x, a, b))
            )

    def reason(at, groups):
        if at in (grouped if groups else eligible):
            return "included"
        if at in w.uncertain:
            return "edge_context"
        if sites[at]["wt"] is None or sites[at]["alt"] is None:
            return "version_specific"
        if g.blocked:
            return "grid_changed"
        if (
            min(abs(at - z) for z in (w.changes if groups else w.edits[tag]))
            <= cfg.guard
        ):
            return "edit_guard"
        return "other_version"

    for at, record in sites.items():
        record["pair_reason"] = reason(at, False)
        record["group_reason"] = reason(at, True)
    return [sites[k] for k in sorted(sites)], coverage, named


def compatible(x, left, right, threshold):
    """Forced and possible rows in each LL/LH/HL/HH group over all completions."""
    check(
        left.any() and right.any() and not (left & right).any(),
        "Disjoint nonempty flank masks required",
    )
    if (x >= 0).all():
        labels = classify(x, left, right, threshold)
        forced = labels[None, :] == np.arange(4)[:, None]
        return forced, forced
    options = []
    for mask in (left, right):
        c = x[:, mask]
        known = (c == 1).sum(1)
        free = (c < 0).sum(1)
        options.append(
            (
                100 * known < threshold * c.shape[1],
                100 * (known + free) >= threshold * c.shape[1],
            )
        )
    possible = np.stack([options[0][k // 2] & options[1][k % 2] for k in range(4)])
    return possible & (possible.sum(0) == 1), possible


def profile(x, required, allowed, left, right, state, threshold):
    """Sufficient counts for each conditional, even at sites defining the group.

    A row is either fixed in the group, cannot join it, or can be added.
    For each position, count optional rows that could join WITH a zero and
    those that could join WITH a one. The two sets may overlap. At a missing
    flank position, the chosen bit must be compatible with that flank's label.
    """
    fixed = x[required]
    out = np.zeros((x.shape[1], 4), dtype=np.int64)
    out[:, 0] = (fixed == 1).sum(0)
    out[:, 1] = (fixed >= 0).sum(0)
    optional = x[allowed & ~required]
    if len(optional):
        zero = optional != 1
        one = optional != 0
        for flank, label in zip((left, right), state, strict=True):
            z = optional[:, flank]
            target = threshold * z.shape[1]
            if label == "H":
                # A free call changed to zero reduces the maximum by one.
                room = 100 * ((z != 0).sum(1) - 1) >= target
                zero[:, flank] &= (z == 0) | room[:, None]
            else:
                # A free call changed to one raises the minimum by one.
                room = 100 * ((z == 1).sum(1) + 1) < target
                one[:, flank] &= (z == 1) | room[:, None]
        out[:, 2] = zero.sum(0)
        out[:, 3] = one.sum(0)
    return out.tolist()


def conditional(values, mandatory, allowed):
    """Sharp conditional mean bounds assuming independent completion of missing bits.

    The label uses only flanks, so an optional row can join a group independently
    of the outside values. For each possible group size the smallest mean uses
    the lowest optional rows and the largest uses the highest.
    """
    n = int(mandatory.sum())
    if n < MIN_COUNT:
        return None, None, None
    lo = (values == 1).mean(1)
    hi = (values != 0).mean(1)
    optional = allowed & ~mandatory

    def extremum(v, upper):
        ordered = np.sort(v[optional])
        if upper:
            ordered = ordered[::-1]
        candidates = (v[mandatory].sum() + np.r_[0.0, np.cumsum(ordered)]) / (
            n + np.arange(len(ordered) + 1)
        )
        return float(candidates.max() if upper else candidates.min())

    low, high = extremum(lo, False), extremum(hi, True)
    sd = (
        float(lo[mandatory].std(ddof=1))
        if not optional.any() and np.array_equal(lo[mandatory], hi[mandatory])
        else None
    )
    return low, high, sd


def annotate(w, tag, cfg, section, measured=False, *, details=True):
    g = grid(w, tag, cfg, groups=True)
    p = g.retained
    center = w.center
    left = (p >= center - cfg.radius) & (p < center)
    right = (p >= center) & (p < center + cfg.radius)
    outer = ~(left | right)
    info = dict(
        left=int(left.sum()),
        right=int(right.sum()),
        outside=int(outer.sum()),
        center=center,
        status="complete",
        groups=[],
    )
    a, b = g.rows(w, tag, section, measured)
    if g.blocked:
        return dict(info, status="grid_changed"), []
    if min(len(a), len(b)) == 0:
        return dict(info, status="no_rows"), []
    if min(info["left"], info["right"]) < cfg.min_sites:
        return dict(info, status="few_flank_sites"), []
    outside_ok = info["outside"] >= cfg.min_sites
    if not outside_ok:
        info["status"] = "flanks_only"
    missing = bool((a < 0).any() or (b < 0).any())
    info["partial_calls"] = missing
    if outside_ok and missing:
        info["status"] = "bounded"
    rows = [dict(state=k) for k in LABELS]
    detail = []
    memberships = {}
    for key, x in (("wt", a), ("alt", b)):
        forced, possible = compatible(x, left, right, cfg.threshold)
        if details:
            memberships[key] = histogram(possible)
        info[key + "_uncertain"] = int((possible.sum(0) > 1).sum())
        for row, must, can in zip(rows, forced, possible, strict=True):
            n = int(must.sum())
            group = dict(
                n=len(x),
                definite=n,
                possible=int(can.sum()),
                outside_low=None,
                outside_high=None,
                sd=None,
            )
            if details:
                group["profile"] = profile(
                    x, must, can, left, right, row["state"], cfg.threshold
                )
            if outside_ok:
                low, high, sd = conditional(x[:, outer], must, can)
                group.update(outside_low=low, outside_high=high, sd=sd)
                if n and details:
                    subset = x[must][:, outer]
                    counts = (subset == 1).sum(0)
                    known = (subset >= 0).sum(0)
                    for z, u, v in zip(p[outer], counts, known, strict=True):
                        detail.append(
                            dict(
                                state=row["state"],
                                version=key,
                                position=int(z),
                                definite=n,
                                called=int(v),
                                protected=int(u),
                            )
                        )
            row[key] = group
    if details:
        info["distance"] = limits(memberships["alt"], memberships["wt"])
        info["memberships"] = memberships
    if not missing and outside_ok:
        codes = np.r_[
            classify(a, left, right, cfg.threshold),
            classify(b, left, right, cfg.threshold),
        ]
        breakdown, results = cells(
            codes,
            np.concatenate((a[:, outer], b[:, outer])).mean(1),
            np.repeat([0, 1], [len(a), len(b)]),
        )
        # This shared routine was written with reference minus alternative.
        # The report consistently presents alternative minus reference.
        info["breakdown"] = dict(
            shared=breakdown["common"],
            total=-breakdown["difference"],
            within=-breakdown["within"],
            remainder=-breakdown["remaining"],
        )
        for group, old in zip(rows, results, strict=True):
            check(
                old["ref"] == group["wt"]["definite"]
                and old["alt"] == group["alt"]["definite"],
                "Group recount failed",
            )
            for k, z in (("wt", "ref"), ("alt", "alt")):
                if old[z] >= MIN_COUNT:
                    check(
                        abs(old["outer_" + z] - group[k]["outside_low"]) < 1e-12,
                        "Group means disagree",
                    )
    return dict(info, groups=rows), detail


def context(w, tag, cfg, section, source, focus):
    """Report a pilot-selected position on other rows and all its close neighbors.

    Full-grid bounds treat each missing bit as free, without switching to
    whichever sites happen to have more readings after the selection.
    """
    if focus is None:
        return []
    g = grid(w, tag, cfg)
    dist = np.abs(g.retained - focus)
    a, b = g.rows(w, tag, section, source == "measured")
    if g.blocked or not min(len(a), len(b)) or not (dist == 0).any():
        return []
    out = []
    for band, use in (
        ("site", dist == 0),
        ("1-15", (dist > 0) & (dist <= 15)),
        ("16-64", (dist > 15) & (dist <= 64)),
        ("65+", dist > 64),
    ):
        v = dict(
            focus=int(focus), distance=band, sites=int(use.sum()), low=None, high=None
        )
        lo, hi = [], []
        for label, arr in (("wt", a), ("alt", b)):
            selected = arr[:, use]
            n = selected.size
            known = int((selected >= 0).sum())
            y = int((selected == 1).sum())
            v[label + "_protected"] = y
            v[label + "_known"] = known
            v[label + "_total"] = n
            if n:
                lo.append(y / n)
                hi.append((y + n - known) / n)
        if lo:
            v.update(low=lo[1] - hi[0], high=hi[1] - lo[0])
        out.append(v)
    return out


def strongest(info):
    """Describe the largest absolute shift with a direction fixed by these calls."""
    candidates = []
    for g in info["groups"]:
        a, b = g["wt"], g["alt"]
        low = b["definite"] / b["n"] - a["possible"] / a["n"]
        high = b["possible"] / b["n"] - a["definite"] / a["n"]
        if low > 1e-12 or high < -1e-12:
            candidates.append((min(abs(low), abs(high)), g["state"], low, high))
    return max(candidates, key=lambda r: r[0], default=(0, None, None, None))[1:]


def sensitivity(w, tag, cfg, source, info):
    """Change one annotation choice at a time without reranking or selecting a winner."""
    from dataclasses import replace

    measured = source == "measured"
    section = slice(None) if measured else slice(64, 192)
    if not measured and any(len(w.predictions[v]) < 192 for v in ("WT", tag)):
        return []
    rows = []
    scenarios = [("default", cfg)]
    for key, values in (
        ("guard", (-1, 5, 10)),
        ("radius", (64, 128, 192)),
        ("threshold", (35, 50, 65)),
    ):
        scenarios.extend(
            (key, replace(cfg, **{key: value}))
            for value in values
            if getattr(cfg, key) != value
        )
    for label, current in scenarios:
        h = (
            info
            if label == "default"
            else annotate(w, tag, current, section, measured, details=False)[0]
        )
        state, low, high = strongest(h)
        rows.append(
            dict(
                varied=label,
                guard=current.guard,
                radius=current.radius,
                threshold=current.threshold,
                status=h["status"],
                left=h["left"],
                right=h["right"],
                outside=h["outside"],
                largest=state,
                low=low,
                high=high,
            )
        )
    return rows
