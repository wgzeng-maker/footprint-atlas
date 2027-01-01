"""Contrast different replacements of the same base on the same assay sites."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm
import numpy as np

from . import letters as out, pairs, rank_grid
from .core import check


def frame(x, cells):
    n = len(x)
    check(0 < n < 2**32, "Unsupported depth")
    width = 1 if n < 256 else 2 if n < 65536 else 4
    missing = (x < 0).sum(0)
    arr = cells if missing.any() else cells[:, 3]
    return out.pack(
        n, (x == 1).sum(0), missing, arr.astype(f"<u{width}").tobytes(), width
    )


def select(cells, depths):
    """Largest unavoidable agreement change between alternatives, with exact ties."""
    best = None
    low = [p[:, 0] + p[:, 3] for p in cells]
    high = [n - p[:, 1] - p[:, 2] for n, p in zip(depths, cells, strict=True)]
    for a, b in combinations(range(1, len(cells)), 2):
        n, m = depths[a], depths[b]
        # Arbitrary precision only matters in very deep unequal panels.
        if n * m > np.iinfo(np.int64).max:
            up = low[b].astype(object) * n - high[a].astype(object) * m
            down = low[a].astype(object) * m - high[b].astype(object) * n
        else:
            up = low[b] * n - high[a] * m
            down = low[a] * m - high[b] * n
        delta = np.maximum(0, np.maximum(up, down))
        k = int(np.argmax(delta))
        key = (-Fraction(int(delta[k]), n * m), a, b, k)
        if best is None or key < best:
            best = key
    return best[1:]


def rank_test(cells, depths, edges):
    """Complete tables only. Compare on the least common integer scale when possible."""
    indices = np.flatnonzero(
        np.logical_and.reduce(
            [h.sum(axis=1) == n for h, n in zip(cells, depths, strict=True)]
        )
    )
    u = lcm(*depths)
    stats = dict(valid=len(indices), pair=0, extra=0, new=0)
    if not len(indices):
        return stats, None
    if u <= 2**48:
        scaled = np.stack(
            [p[indices] * (u // n) for p, n in zip(cells, depths, strict=True)]
        )
        a, b = rank_grid.columns(scaled)
        stats.update(
            pair=int(np.count_nonzero(a)),
            extra=int(np.count_nonzero(b > a)),
            new=int(np.count_nonzero((a == 0) & (b > 0))),
        )
        k = int(indices[(b - a).argmax()])
    else:
        winner = 0
        k = None
        for i in indices:
            q = rank_grid.fit([p[i] for p in cells])
            stats["pair"] += int(q.pair > 0)
            stats["extra"] += int(q.extra > 0)
            stats["new"] += int(q.extra > 0 and q.pair == 0)
            if q.extra > winner:
                winner = q.extra
                k = i
    return stats, [int(e[k]) for e in edges] if stats["extra"] else None


def compare(row, batches, points):
    """No refitting after the first batch. Protect the sign even with partial calls."""
    i, j = out.locate(row, row["lead"])
    a, b = [row["versions"].index(t) for t in row["contrast"]]
    bounds = []
    for name in batches:
        parts = row["blocks"][name]
        bounds.append(
            out.difference(out.table(parts[a], i, j), out.table(parts[b], i, j))
        )
    lo, hi = bounds[0]
    if lo <= 0 <= hi:
        return "unknown" if lo < hi else "weak"
    sign = 1 if lo > 0 else -1
    adequate = [100 * (lo if sign > 0 else -hi) >= points for lo, hi in bounds]
    if not adequate[0]:
        return "weak"
    if len(batches) == 1:
        return "observed"
    return "repeated" if all(adequate) else "failed"


def grid(w, site, tags, guard):
    pools = [set(map(int, w.positions[t])) for t in tags]
    uncertain = set(w.uncertain)
    good = []
    omissions = []
    changed = False
    for p in sorted(set.union(*pools)):
        present = "".join(str(int(p in s)) for s in pools)
        if "0" in present:
            reason = "absent"
            changed = True
        elif p in uncertain:
            reason = "border"
        elif abs(p - site) <= guard:
            reason = "guard"
        else:
            good.append(p)
            continue
        omissions.append([p, reason, present])
    return good, omissions, changed


def verify_substitutions(w, site, tags):
    if not w.archive_original:
        variants = [w.alleles.get(t) for t in tags]
        check(
            all(
                v
                and len(v) == 1
                and v[0][0] == site
                and v[0][1] in ("A", "C", "G", "T")
                for v in variants
            ),
            "Cannot verify single-base substitutions",
        )
        check(
            len({v[0][1] for v in variants}) == len(tags),
            f"Duplicated alternative at {w.name} {site}. Keep replicates separate",
        )
    check(1 <= len(tags) <= 3, "Expected one through three alternatives at a base")


def single_groups(w):
    """Group substitutions at one base, validating before scoring or selection."""
    by = defaultdict(list)
    for tag, changed in sorted(w.edits.items()):
        if len(changed) == 1:
            by[int(changed[0])].append(tag)
    for site, tags in sorted(by.items()):
        verify_substitutions(w, site, tags)
        yield site, tags


def scan(w, site, tags, doc):
    verify_substitutions(w, site, tags)
    versions = ["WT"] + tags
    sites, excluded, changed = grid(w, site, versions, doc["guard"])
    measured = doc["source"] == "measured"
    calls = w.measured if measured else w.predictions
    depths = [len(calls[t]) for t in versions]
    row = dict(
        window=w.name,
        site=site,
        versions=versions,
        sites=sites,
        excluded=excluded,
        changed=changed,
        depths=depths,
        start=w.start,
        stop=w.stop,
        pairs=0,
    )
    if len(tags) == 1:
        return dict(row, status="single")
    if changed and not doc["shared"]:
        return dict(row, status="changed")
    if len(sites) < 2:
        return dict(row, status="few_sites")
    size = doc["batch_size"]
    if min(depths) < (1 if measured else 3 * size):
        return dict(row, status="few_rows")
    idx = [np.searchsorted(w.positions[t], sites) for t in versions]
    ij = np.triu_indices(len(sites), 1)
    edges = tuple(np.array(sites)[q] for q in ij)
    row.update(pairs=len(ij[0]), blocks={}, rank={})
    for k, name in enumerate(doc["batches"]):
        section = slice(None) if measured else slice(k * size, (k + 1) * size)
        data = [calls[t][section][:, idx[j]] for j, t in enumerate(versions)]
        ns = [len(x) for x in data]
        cells = [pairs.counts(x, ij) for x in data]
        row["blocks"][name] = [frame(x, h) for x, h in zip(data, cells, strict=True)]
        row["rank"][name], rank_lead = rank_test(cells, ns, edges)
        if k == 0:
            a, b, h = select(cells, ns)
            row.update(
                contrast=[versions[a], versions[b]],
                lead=[int(e[h]) for e in edges],
                rank_lead=rank_lead,
            )
    row["status"] = compare(row, doc["batches"], doc["points"])
    return row


def reserve(row, extra, w):
    """Descriptive archive check only. Keep the selected pair even when it fails."""
    tags = ["WT", *row["contrast"]]
    n = [len(extra.get(t, ())) for t in tags]
    size = min(n[1:])
    info = dict(available=n, versions=tags, n=size)
    if not size:
        return info
    check(size % 2 == 0 and n[0] >= size, "Unexpected additional block depth")
    ix = np.searchsorted(w.positions["WT"], row["lead"])
    stages = []
    for start in (0, size // 2):
        section = slice(start, start + size // 2)
        stages.append(
            [
                list(
                    map(
                        int,
                        np.bincount(
                            2 * extra[t][section, ix[0]] + extra[t][section, ix[1]],
                            minlength=4,
                        ),
                    )
                )
                for t in tags
            ]
        )
    return dict(info, halves=stages)


def screen(
    blocks,
    *,
    source="predicted",
    shared=False,
    guard=5,
    batch_size=64,
    points=10,
    include_reserve=True,
):
    check(source in ("measured", "predicted"), "Select measured or predicted calls")
    check(type(guard) is int and -1 <= guard <= 1024, "Use a guard from -1 to 1024")
    check(
        type(points) is int and 1 <= points <= 100,
        "Use a cutoff from 1 to 100 percentage points",
    )
    check(
        type(batch_size) is int and 0 < batch_size < 2**32,
        "Require a positive prediction batch size below 2^32",
    )
    measured = source == "measured"
    archive = all(w.archive_original for w in blocks)
    check(
        not any(w.archive_original for w in blocks) or archive and not measured,
        "Archived edits are predictions only",
    )
    more = {}
    if archive and include_reserve:
        from .within_scan import supplements

        more = supplements(blocks)
    doc = dict(
        format=out.FORMAT,
        source=source,
        label=" · ".join(sorted(set(w.label for w in blocks))),
        guard=guard,
        points=points,
        shared=bool(shared),
        batch_size=None if measured else batch_size,
        batches=["measured"] if measured else ["pilot", "second", "third"],
        rows=[],
        reference={},
        skipped_multiple=0,
    )
    for w in blocks:
        by = defaultdict(list)
        for tag, changed in sorted(w.edits.items()):
            if len(changed) != 1:
                doc["skipped_multiple"] += 1
                continue
            by[int(changed[0])].append(tag)
        for p, tags in sorted(by.items()):
            row = scan(w, p, tags, doc)
            if archive and row.get("blocks"):
                if w.name not in doc["reference"]:
                    ref = w.measured["WT"]
                    doc["reference"][w.name] = dict(
                        sites=list(map(int, w.positions["WT"])),
                        frame=frame(
                            ref, pairs.counts(ref, np.triu_indices(ref.shape[1], 1))
                        ),
                    )
                if include_reserve:
                    row["reserve"] = reserve(row, more.get(w.name, {}), w)
            doc["rows"].append(row)
    check(doc["rows"], "No single substitutions in this panel")
    return doc
