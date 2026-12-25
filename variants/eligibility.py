"""Adapt aligned two-enzyme predictions. Keep eligibility separate from the filter."""

import json
from pathlib import Path
import re
import sys
from dataclasses import dataclass

import numpy as np

if __package__ and __package__.startswith("footprint_atlas."):
    from ..whole.panel import WIDTHS, check, from_json
else:
    if not __package__:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from whole.panel import WIDTHS, check, from_json


@dataclass
class Window:
    name: str
    start: int
    stop: int
    positions: dict
    draws: dict
    edited: dict
    source: str

    @property
    def changes(self):
        return sorted(set().union(*self.edited.values()))

    def reason(self, version):
        """No silent projection, no filling missing calls with zeros."""
        if not np.array_equal(self.positions["WT"], self.positions[version]):
            return "grid_changed"
        pair = [self.draws[v] for v in ("WT", version)]
        if min(map(len, pair)) < 192:
            return "few_draws"
        if any((x[:192] == -1).any() for x in pair):
            return "missing_calls"
        return ""


def archived(windows):
    for name, (p, samples) in windows.items():
        yield Window(
            name,
            512,
            1536,
            {k: p for k in samples},
            samples,
            {k: tuple(map(int, re.findall(r"\d+", k))) for k in samples if k != "WT"},
            "SMFNet simulation",
        )


def unique(pairs):
    obj = dict(pairs)
    check(len(pairs) == len(obj), "Duplicate JSON key")
    return obj


def supplied(path):
    if path:
        doc = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
        source = "Supplied predictions"
    else:
        doc = demo()
        source = "Synthetic example"
    names = set()
    windows = set()
    for r in from_json(doc):
        check(r.name.lower() not in windows, "Window names differ only by case")
        windows.add(r.name.lower())
        changes = {}
        for v in r.samples:
            if v == "WT":
                continue
            key = (r.name + "-" + v).lower()
            check(key not in names, "Ambiguous output name " + key)
            # Local files use names only. Long labels are shortened in diagram headers.
            check(
                len(key) <= 180,
                "Combined window and version labels exceed 180 characters",
            )
            names.add(key)
            at = tuple(map(int, r.edits(v)))
            check(at, f"{r.name} {v} has the same DNA as WT")
            changes[v] = at
        check(changes, "Need an alternative to WT in " + r.name)
        yield Window(
            r.name,
            r.lo,
            r.hi,
            {k: s.sites for k, s in r.samples.items()},
            {k: s.model for k, s in r.samples.items()},
            changes,
            source,
        )


def demo():
    """Construct a small deterministic software fixture, without a model or measured data."""
    dna = "GCTT" * 128

    def sample(offset, reverse=False, missing=False):
        seq = dna if offset is None else dna[:offset] + "A" + dna[offset + 1 :]
        rows = []
        for i in range(192):
            inside = i % 2
            outside = inside ^ reverse
            calls = [
                str(inside if 63 <= j < 447 else outside)
                for j in range(1, len(dna), 4)
                if seq[j - 1] == "G"
            ]
            if i == 66 and missing:
                calls[1] = "?"
            rows.append("".join(calls))
        return dict(dna=seq, model=rows)

    samples = {
        "WT": sample(None),
        "same": sample(254),
        "reverse": sample(255, True),
        "lost": sample(256),
        "incomplete": sample(258, missing=True),
    }
    return {"windows": [dict(name="test", samples=samples)]}


def covered(sites, start, stop, width):
    """Count all sliding windows with 0, 1 or 2+ eligible targets, in linear time."""
    size = stop - start
    if size < width:
        return 0, 0, 0
    hits = np.zeros(size + 1, dtype=int)
    hits[sites - start + 1] = 1
    np.cumsum(hits, out=hits)
    count = hits[width:] - hits[:-width]
    return tuple(np.bincount(np.minimum(count, 2), minlength=3))


def distance(where, edits):
    """Distance from each site to the nearest edit anywhere in the window's list."""
    # A multi-substitution label can list the rightmost edit first.
    all_changes = np.sort(np.asarray(edits))
    nearest = np.searchsorted(all_changes, where)
    return np.minimum(
        abs(where - all_changes[np.maximum(nearest - 1, 0)]),
        abs(where - all_changes[np.minimum(nearest, len(all_changes) - 1)]),
    )


def observations(w, version, meta):
    """Per-version opportunities, per-site status and raw evaluation means if complete."""
    ref, alt = w.positions["WT"], w.positions[version]
    where = np.union1d(ref, alt)
    distances = distance(where, w.changes)
    lookup = [{p: j for j, p in enumerate(grid)} for grid in (ref, alt)]
    mid, radius = meta["center"], meta["radius"]

    def protection(k):
        a = w.draws[k][64:192]
        if len(a) != 128:
            return {}
        return {
            p: y.mean()
            for p, y in zip(w.positions[k], a.T, strict=True)
            if (y >= 0).all()
        }

    fx, fy = protection("WT"), protection(version)
    for p, d in zip(where, distances, strict=True):
        both = p in lookup[0] and p in lookup[1]
        if p < mid - radius:
            area = "outer_left"
        elif p < mid:
            area = "left"
        elif p < mid + radius:
            area = "right"
        else:
            area = "outer_right"
        yield dict(
            region=meta["region"],
            position=p,
            part=area,
            eligible_ref=int(p in lookup[0]),
            eligible_alt=int(p in lookup[1]),
            nearest_window_edit=d,
            in_buffer=int(d <= meta["guard"]),
            used=int(meta["status"] == "usable" and both and d > meta["guard"]),
            original_protection=fx.get(p, ""),
            edited_protection=fy.get(p, ""),
        )


def visibility(w, version, meta):
    """Compute experimental opportunities before any guard and display opportunities after."""
    for grid in ("original", "edited", "comparison"):
        p = w.positions["WT" if grid != "edited" else version]
        if grid == "comparison":
            if meta["status"] != "usable":
                continue
            p = p[distance(p, w.changes) > meta["guard"]]
        for width in WIDTHS:
            zero, one, many = covered(p, w.start, w.stop, width)
            yield dict(
                region=meta["region"],
                grid=grid,
                width=width,
                placements=zero + one + many,
                zero=zero,
                one=one,
                two_or_more=many,
            )
