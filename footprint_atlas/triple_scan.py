"""Pick three-site examples using early forecasts, then keep both later checks."""

from dataclasses import dataclass
from math import comb
import numpy as np

from . import data, shapes, triples as tr, triple_change as effect
from .core import check
from .triple_view import FORMAT

BANDS = ("spaced", "nearby")


def demo():
    pos = np.array([12, 86, 164])
    rows = np.array(tr.WORDS)
    versions = {
        "WT": [13, 3, 3, 13, 3, 13, 13, 3],
        "A40T": [3, 13, 13, 3, 13, 3, 3, 13],
    }
    x = {
        k: np.tile(np.repeat(rows, v, axis=0), (3, 1)).astype(np.uint8)
        for k, v in versions.items()
    }
    measured = x["WT"][:64].astype(np.int8)
    measured[:6, 1] = -1
    return data.Block(
        "demo",
        0,
        180,
        {t: pos for t in x},
        x,
        {"WT": measured},
        {"A40T": (40,)},
        "Constructed three-position example",
        "synthetic",
    )


def inspect(grid, v, ijk):
    """Describe an already chosen triple using both versions and coverage."""
    offset = np.asarray(ijk, dtype=int)
    check(
        offset.shape == (3,)
        and np.all(np.diff(offset) > 0)
        and 0 <= offset[0]
        and offset[2] < len(grid.sites),
        "Expected three distinct increasing site indices",
    )

    def hist(index):
        arr = grid.versions[index][:192, offset].astype(int)
        counts = arr @ np.array([4, 2, 1])
        return [np.bincount(x, minlength=8).tolist() for x in counts.reshape(3, 64)]

    stats = effect.compare(hist(0), hist(v))
    observed = (
        None if grid.original is None else effect.observed(grid.original[:, offset])
    )
    return dict(sites=grid.sites[offset].tolist(), observed=observed, **stats)


@dataclass
class Pick:
    count: int = 0
    tied: int = 0
    top: float = 0.0
    which: tuple | None = None

    def consider(self, idx, mask, rank):
        self.count += int(mask.sum())
        self.tied += int(np.sum((rank == 0) & mask))
        score = np.where(mask, np.abs(rank), 0.0)
        k = int(np.argmax(score))
        if score[k] > self.top:
            self.top = float(score[k])
            self.which = tuple(int(x) for x in idx[:, k])


def masks(pos, idx, separation):
    far = np.min(np.diff(pos[idx], axis=0), axis=0) >= separation
    return dict(spaced=far, nearby=~far)


def select(grid, which, separation=50, consumer=None):
    """Optional consumer gets the held-out batches for panel evaluation only."""
    if separation < 0:
        raise ValueError("Separation must be nonnegative")
    result = {k: {band: Pick() for band in BANDS} for k in which}
    count = 64 if consumer is None else 192
    versions = {k: tr.binary(grid.versions[k][:count]) for k in (0, *which)}
    for idx in tr.indices(len(grid.sites)):
        gap = masks(grid.sites, idx, separation)
        wt = tr.cells(versions[0][:, :, :1], idx).T
        if consumer is not None:
            consumer.reference(idx, gap, wt, effect.block_cells(versions[0], idx))
        for v in which:
            edited = tr.cells(versions[v][:, :, :1], idx).T
            rank, raw, _ = effect.contrast(wt, edited)
            for band, mask in gap.items():
                result[v][band].consider(idx, mask, rank)
            if consumer is not None:
                consumer.edit(
                    v, edited, rank, raw, effect.block_cells(versions[v], idx)
                )
    for choices in result.values():
        check(
            sum(x.count for x in choices.values()) == comb(len(grid.sites), 3),
            "Incomplete search",
        )
    return result


def choices(w, grid, edit=None):
    ids = [
        v for v, t in enumerate(grid.tags) if v and (edit is None or w.key(t) == edit)
    ]
    check(ids, "No matching single edit in " + w.name)
    return ids


def rows(w, grid, selections, separation):
    for v, panels in selections.items():
        for band, pick in panels.items():
            tag = grid.tags[v]
            r = dict(
                window=w.name,
                edit=w.key(tag),
                base=int(w.edits[tag][0]),
                band=band,
                triples=pick.count,
                tied=pick.tied,
            )
            item = None if pick.which is None else inspect(grid, v, pick.which)
            if item is not None:
                check(
                    abs(abs(item["rank"][0]) - pick.top) < 1e-10, "Pilot rank changed"
                )
                check(
                    (min(np.diff(item["sites"])) >= separation) == (band == "spaced"),
                    "Gap class changed",
                )
            yield dict(**r, example=item)


def place(grid, sites):
    check(
        len(sites) == 3 and sorted(set(sites)) == list(sites),
        "Enter three distinct sites in increasing order",
    )
    check(
        np.isin(sites, grid.sites).all(),
        "Choose three retained coordinates beyond the guard on the shared grid",
    )
    return np.searchsorted(grid.sites, sites)


def region(w, grid):
    all_sites = np.unique(np.concatenate([w.positions[k] for k in grid.tags]))
    original = w.measured.get("WT")
    evidence = {}
    if original is not None and len(original):
        evidence = {
            int(p): int(n)
            for p, n in zip(w.positions["WT"], (original >= 0).sum(axis=0), strict=True)
        }
    retained = set(map(int, grid.sites))
    shared = set.intersection(*(set(map(int, w.positions[t])) for t in grid.tags))
    items = []
    for site in all_sites:
        p = int(site)
        reason = (
            "retained"
            if p in retained
            else "grid differs"
            if p not in shared
            else "uncertain"
            if p in w.uncertain
            else "guard"
        )
        items.append(dict(site=p, why=reason, calls=evidence.get(p)))
    return dict(
        window=w.name,
        versions=len(grid.tags) - 1,
        retained=len(retained),
        positions=items,
        recorded=None if original is None or not len(original) else len(original),
        rows={t: len(w.predictions[t]) for t in grid.tags},
    )


def run(
    blocks,
    source,
    guard=5,
    shared=False,
    separation=50,
    edit=None,
    window=None,
    sites=None,
    progress=None,
):
    """Screen single edits. A manual request cannot masquerade as a pilot nomination."""
    check(guard >= 0 and separation >= 0, "Use nonnegative distances")
    check(not (sites is not None and not edit), "--sites requires --edit")
    check(not (edit and window), "Use --edit or --window, not both")
    inventory = []
    examples = []
    # Selectors affect what is displayed, never the multiple-test denominator.
    tests = 0
    for w in blocks:
        singles = sum(len(changes) == 1 for changes in w.edits.values())
        if not singles:
            continue
        tests += singles
        if window and w.name != window:
            continue
        if edit and edit not in {w.key(tag) for tag in w.edits}:
            continue
        grid = shapes.prepare(w, guard, shared, minimum=1, keep_sparse=True)
        ids = choices(w, grid, edit)
        inventory.append(region(w, grid))
        if sites is not None:
            v = ids[0]
            examples.append(
                dict(
                    window=w.name,
                    edit=edit,
                    base=int(w.edits[grid.tags[v]][0]),
                    band="manual",
                    triples=1,
                    tied=None,
                    example=inspect(grid, v, place(grid, sites)),
                )
            )
        else:
            picks = select(grid, ids, separation)
            examples.extend(rows(w, grid, picks, separation))
        if progress is not None:
            progress(len(inventory))
    check(inventory and examples, "No matching single-edit predictions")
    return dict(
        format=FORMAT,
        source=source,
        guard=guard,
        shared=shared,
        separation=separation,
        manual=sites is not None,
        tests=tests,
        windows=inventory,
        panels=examples,
    )
