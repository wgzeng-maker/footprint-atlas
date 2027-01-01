"""Scan the full guarded grid before choosing a small set of readout pairs."""

from collections import defaultdict
from math import comb

import numpy as np

from . import pairs, side_scan, sides
from .core import check
from .compact import FORMAT, classify, read
from .cover import minimum
from .letter_scan import grid, frame, single_groups


def bounds(wt, alt, n):
    """Inclusive limits on the difference in number agreeing, edit minus WT."""
    return (
        alt[:, 0] + alt[:, 3] + wt[:, 1] + wt[:, 2] - n,
        n - alt[:, 1] - alt[:, 2] - wt[:, 0] - wt[:, 3],
    )


def flags(batches, n, points):
    ranges = [bounds(x, y, n) for x, y in batches]

    def passes(d):
        return d * 100 >= points * n

    (lo, hi), (lo2, hi2) = ranges
    up = passes(lo) & passes(lo2)
    down = passes(-hi) & passes(-hi2)
    possible = (passes(hi) & passes(hi2)) | (passes(-lo) & passes(-lo2))
    uncertain = possible & ~(up | down)
    return up.astype(np.int8) - down.astype(np.int8), int(uncertain.sum())


def extend(links, row, extra, original):
    tag = row["version"]
    if tag not in extra or "WT" not in extra:
        return
    x, y = extra["WT"], extra[tag]
    n = min(len(x), len(y))
    check(n > 0 and n % 2 == 0, "Unpaired additional rows")
    h = n // 2
    # The locked extra panels are aligned with the original coordinates.
    # Additional rows are queryable even for pairs below the scan cutoff.
    cols = np.searchsorted(original, row["sites"])
    row["extra"] = [packed(y[k : k + h, cols]) for k in (0, h)]
    if not links:
        return
    i, j = (np.searchsorted(original, [q[k] for q in links]) for k in (0, 1))

    def table(z):
        return [pairs.counts(z[:h], (i, j)), pairs.counts(z[h:n], (i, j))]

    ref = table(x)
    alt = table(y)
    for link, a, b, c, d in zip(links, *ref, *alt, strict=True):
        link.append(
            [
                *map(int, a + b),
                *map(int, c + d),
                int(c[0] + c[3] - a[0] - a[3]),
                int(d[0] + d[3] - b[0] - b[3]),
            ]
        )


def packed(x):
    return frame(x, pairs.counts(x, np.triu_indices(x.shape[1], 1)))


def by_sites(region, both):
    """Alternative list of the same length, with no pairing information in its score."""
    k = len(region["selected"])
    if not k:
        return []
    pos = np.array(region["sites"])
    best = np.full((len(pos), len(pos)), -1, dtype=np.int64)
    for row in region["edits"]:
        if not row.get("blocks"):
            continue
        cols = np.searchsorted(pos, row["sites"])
        i, j = np.triu_indices(len(cols), 1)
        x, y = cols[i], cols[j]
        valid = np.ones(len(i), dtype=bool)

        def product(frame, a, b):
            n = frame["n"]
            # n**2 may exceed int64 for an unusually deep input.
            count = np.array(frame["ones"], dtype=object if n >= 2**31 else np.int64)
            missing = np.asarray(frame["missing"])
            valid[:] &= (missing[a] == 0) & (missing[b] == 0)
            return count[a] * count[b] + (n - count[a]) * (n - count[b])

        d, e = [
            product(t, i, j) - product(u, x, y)
            for u, t in zip(region["blocks"], row["blocks"], strict=True)
        ]
        stable = ((d > 0) & (e > 0)) | ((d < 0) & (e < 0))
        score = np.where(stable, np.minimum(abs(d), abs(e)), 0)
        if score.dtype == object and best.dtype != object:
            best = best.astype(object)
        best[x, y] = np.maximum(best[x, y], np.where(valid, score, -1))
    if both is None:
        both = np.zeros(best.shape, dtype=int)
    else:
        best[both < 20] = -1
    i, j = np.nonzero(best >= 0)
    order = np.lexsort((j, i, -both[i, j], -best[i, j]))[:k]
    return [[int(pos[i[t]]), int(pos[j[t]])] for t in order]


def compare(w, t, p, tags, opts, reason, extra):
    # Row selection never uses a position from an incompatible sequence.
    sites, excluded, changed = grid(w, p, ["WT", *tags], opts["guard"])
    row = dict(
        edit=w.key(t),
        site=p,
        version=t,
        sites=sites,
        excluded=excluded,
        tags=["WT", *tags],
        changed=changed,
        status=reason or "",
        links=[],
        pairs=0,
        uncertain=0,
    )
    if reason:
        return row
    if changed and not opts["shared"]:
        return dict(row, status="changed")
    if len(sites) < 2:
        return dict(row, status="few_sites")
    n = opts["size"]
    start = opts["skip"]
    end = start + n * 2
    if any(len(w.predictions[k]) < end for k in ("WT", t)):
        return dict(row, status="few_rows")
    x, y = (
        w.predictions[k][start:end][:, np.searchsorted(w.positions[k], sites)]
        for k in ("WT", t)
    )
    if opts["funded"] and min(x.min(), y.min()) < 0:
        return dict(row, status="missing")
    ij = np.triu_indices(len(sites), 1)
    stages = []
    row["blocks"] = []
    for start in (0, n):
        z = y[start : start + n]
        a, b = pairs.counts(x[start : start + n], ij), pairs.counts(z, ij)
        stages.append((a, b))
        row["blocks"].append(frame(z, b))
    direction, row["uncertain"] = flags(stages, n, opts["points"])
    row["sides"] = side_scan.search(sites, (x, y), stages, n, opts["points"])
    row["pairs"] = comb(len(sites), 2)
    links = row["links"]
    for k in np.flatnonzero(direction):
        links.append([sites[ij[0][k]], sites[ij[1][k]], int(direction[k])])
    row["status"] = "flag" if links else "unknown" if row["uncertain"] else "below"
    extend(links, row, extra, w.positions["WT"])
    return row


def region(w, opts, more, plan):
    raw = w.positions["WT"]
    ref = w.measured.get("WT")
    valid = None
    if ref is not None and len(ref):
        check(
            ref.ndim == 2
            and ref.shape[1] == len(raw)
            and np.isin(ref, [-1, 0, 1]).all(),
            "Invalid original observations",
        )
        valid = (ref >= 0).astype(np.int64)
    region = dict(
        name=w.name,
        start=int(w.start),
        stop=int(w.stop),
        sites=list(map(int, raw)),
        edits=[],
        skipped=0,
        measured=None,
        blocks=[],
        observed=None,
    )
    needs = defaultdict(set)
    region["skipped"] = sum(len(ps) != 1 for ps in w.edits.values())
    for p, tags in single_groups(w):
        for tag in tags:
            reason = None
            if plan is not None:
                decision = plan[w.key(tag)]
                if decision not in ("priority", "audit"):
                    reason = "deferred" if decision == "defer" else "unresolved"
            row = compare(
                w, tag, p, tags if opts["grouped"] else [tag], opts, reason, more
            )
            region["edits"].append(row)
            for i, j, d, *_ in row["links"]:
                needs[row["edit"], d].add((i, j))
    quality = {}
    both = None
    if any(r.get("blocks") for r in region["edits"]):
        n = opts["size"]
        region["blocks"] = [
            packed(w.predictions["WT"][k : k + n])
            for k in (opts["skip"], opts["skip"] + n)
        ]
        for h in sorted(
            {r["extra"][0]["n"] for r in region["edits"] if r.get("extra")}
        ):
            region.setdefault("extra", {})[str(h)] = [
                packed(more["WT"][k : k + h]) for k in (0, h)
            ]
        if valid is not None:
            region["measured"] = len(ref)
            region["observed"] = packed(ref)
            left = np.maximum.accumulate(valid, axis=1)
            right = np.maximum.accumulate(valid[:, ::-1], axis=1)[:, ::-1]
            spans = left.T @ right
            region["spans"] = [spans[i, i + 1 :].tolist() for i in range(len(raw))]
            # Only the archived comparison has a designated independent prefix
            # for this check. Never open skipped input rows or pilot-only plans.
            if w.archive_original and not opts["funded"] and opts["skip"] >= 64:
                region["prefix"] = packed(w.predictions["WT"][:64])
            both = valid.T @ valid
            loc = {int(a): i for i, a in enumerate(raw)}
            quality = {
                p: int(both[loc[p[0]], loc[p[1]]]) for p in set().union(*needs.values())
            }
    display = minimum(needs, quality)
    chosen = set(display.selected)
    region.update(
        targets=len(needs),
        exact=display.exact,
        selected=list(map(list, display.selected)),
        required=sorted(map(list, display.required)) if display.exact else None,
        optional=sorted(map(list, display.possible - chosen))
        if display.exact
        else None,
    )
    check(all(chosen & v for v in needs.values()), "Display omitted a direction")
    region["by_sites"] = by_sites(region, both)
    side_scan.reference(region, ref if valid is not None else None)
    for r in region["edits"]:
        for name, _ in sides.NAMES:
            pick = r.get("sides", {}).get(name)
            if pick and r.get("extra"):
                batches = sides.estimates(region, r, pick["sites"])
                pick["repeat"] = sides.checked(
                    batches, pick["direction"], opts["points"]
                )
        # Secondary optimization over the whole display can still sacrifice
        # readability on a particular direction. Keep those alternatives visible.
        if quality:
            for sign in (1, -1):
                options = needs.get((r["edit"], sign))
                if not options:
                    continue
                best = min(options, key=lambda p: (-quality[p], p))
                shown = max(quality[p] for p in options & chosen)
                if quality[best] > shown:
                    r.setdefault("readable", []).append(
                        [*best, sign, quality[best], shown]
                    )
        if r["uncertain"]:
            r["ambiguous"] = [
                p
                for p in region["selected"]
                if all(x in r["sites"] for x in p)
                and classify(read(region, r, p)[0], opts["points"]) == "unresolved"
            ]
    return region


def screen(blocks, *, guard=5, shared=False, skip=64, size=64, points=10, plan=None):
    funded = plan is not None
    if funded:
        guard, shared, skip = (
            plan["options"]["guard"],
            plan["options"]["shared"],
            plan["check_start"],
        )
        check(size == 64 and points == 10, "Use the funded target")
    check(type(guard) is int and -1 <= guard <= 1024, "Guard must be from -1 to 1024")
    check(type(skip) is int and skip >= 0, "Skip a nonnegative number of rows")
    check(type(size) is int and 1 <= size < 2**32, "Invalid batch size")
    check(
        type(points) is int and 1 <= points <= 100,
        "Specify whole percentage points from 1 to 100",
    )
    archive = all(w.archive_original for w in blocks)
    check(
        archive or not any(w.archive_original for w in blocks),
        "Mixed prediction origins",
    )
    options = dict(
        guard=guard,
        shared=bool(shared),
        skip=skip,
        size=size,
        points=points,
        funded=funded,
        grouped=funded and plan["options"]["unit"] == "base",
    )
    decisions = {r["edit"]: r["decision"] for r in plan["records"]} if funded else None
    more = {}
    if archive and not funded and skip + 2 * size <= 192:
        from .within_scan import supplements

        more = supplements(blocks)
    regions = [region(w, options, more.get(w.name, {}), decisions) for w in blocks]
    check(any(r["edits"] for r in regions), "No single substitutions")
    return dict(
        format=FORMAT,
        label=" · ".join(sorted({w.label for w in blocks})),
        archive=archive,
        **options,
        windows=regions,
    )
