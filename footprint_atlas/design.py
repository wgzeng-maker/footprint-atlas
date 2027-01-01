"""Keep screening independent of later draws and quantify missed follow-ups."""

from dataclasses import dataclass
from hashlib import sha256
import math
from random import Random

import numpy as np

from .core import check, distance, scan
from .data import fingerprint


@dataclass(frozen=True)
class Settings:
    budget: int | None = None
    audit: float = 0.10
    seed: int = 8129
    guard: int = 5
    radius: int = 192
    threshold: int = 50
    min_sites: int = 5
    site_points: float = 5
    pair_points: float = 10
    shared: bool = False
    mode: str = "predicted"
    rank: str = "sites"

    def __post_init__(self):
        check(
            self.budget is None or (type(self.budget) is int and self.budget >= 0),
            "Negative budget",
        )
        check(0 <= self.audit <= 1, "Use a fraction between 0 and 1 for the audit")
        check(
            -1 <= self.guard <= 1024 and 0 < self.radius <= 1024,
            "Guard must be -1 to 1024, radius 1 to 1024",
        )
        check(
            0 < self.threshold <= 100 and self.min_sites >= 1,
            "Invalid group threshold or site count",
        )
        check(
            0 <= self.site_points <= 100 and 0 < self.pair_points <= 100,
            "Invalid change thresholds",
        )
        check(self.mode in ("predicted", "measured", "both"), "Invalid source")
        check(
            self.rank in ("sites", "pairs", "window", "peak_site", "peak_pair"),
            "Invalid ranking",
        )


@dataclass(frozen=True)
class Grid:
    """Relative indices into each of the two original data arrays."""

    p: np.ndarray
    wt: np.ndarray
    alt: np.ndarray
    changed: bool
    mask: np.ndarray
    blocked: bool

    @property
    def retained(self):
        return self.p[self.mask]

    def rows(self, w, tag, section=slice(None), measured=False):
        data = w.measured if measured else w.predictions
        return tuple(
            data[k][section][:, index[self.mask]]
            for k, index in (("WT", self.wt), (tag, self.alt))
        )


def grid(w, tag, cfg, *, groups=False):
    ref, alt = w.positions["WT"], w.positions[tag]
    changed = not np.array_equal(ref, alt)
    p, wt, other = np.intersect1d(ref, alt, assume_unique=True, return_indices=True)
    edits = w.changes if groups else w.edits[tag]
    keep = (distance(p, edits) > cfg.guard) & ~np.isin(p, w.uncertain)
    if groups and cfg.shared:
        # All alternatives in this window need the same definition of a label.
        for coords in w.positions.values():
            keep &= np.isin(p, coords)
    return Grid(p, wt, other, changed, keep, changed and not cfg.shared)


def signature(w, tag, depth=64):
    """Identify only the two pilot prefixes. Additional rows cannot affect the signature."""
    metadata = [w.key(tag), w.sequence_hash, w.start, w.stop, w.edits[tag], w.uncertain]
    for key in ("WT", tag):
        x = w.predictions[key][:depth].astype("i1", copy=False)
        metadata.append(
            (w.positions[key].tolist(), len(x), sha256(x.tobytes()).hexdigest())
        )
    return fingerprint(metadata)


def pilot(w, tag, cfg):
    g = grid(w, tag, cfg)
    p = g.retained
    row = dict(
        edit=w.key(tag),
        window=w.name,
        version=tag,
        signature=signature(w, tag),
        positions=len(p),
        grid_changed=g.changed,
        decision="unresolved",
        reason="",
    )
    a, b = g.rows(w, tag, slice(64))
    if g.blocked:
        return dict(row, reason="grid_changed")
    if len(p) < 2:
        return dict(row, reason="few_sites")
    if min(len(a), len(b)) < 64:
        return dict(row, reason="few_draws")
    if (a < 0).any() or (b < 0).any():
        return dict(row, reason="missing_pilot_calls")
    stats = scan(a, b, np.triu_indices(len(p), 1))
    k = int(np.abs(stats.same).argmax())
    j = int(np.abs(stats.profile).argmax())
    return dict(
        row,
        decision="eligible",
        sites=float(np.abs(stats.profile).mean() / 64),
        pairs=float(np.abs(stats.same).mean() / 64),
        window_mean=float(abs(stats.profile.mean()) / 64),
        peak_site=abs(int(stats.profile[j])) / 64,
        peak_pair=abs(int(stats.same[k])) / 64,
        position=int(p[j]),
        left=int(p[stats.ij[0][k]]),
        right=int(p[stats.ij[1][k]]),
        pilot_pair=int(stats.same[k]) / 64,
    )


def choose(rows, cfg):
    by_score = "window_mean" if cfg.rank == "window" else cfg.rank
    rows = sorted(rows, key=lambda r: r["edit"])
    check(len({r["edit"] for r in rows}) == len(rows), "Ambiguous edit names")
    eligible = sorted(
        (r for r in rows if r["decision"] == "eligible"),
        key=lambda r: (-r[by_score], r["edit"]),
    )
    n = len(eligible)
    k = min(cfg.budget, n) if cfg.budget is not None else (n * 287 + 789) // 790
    remainder = sorted(r["edit"] for r in eligible[k:])
    sample = set(
        Random(cfg.seed).sample(remainder, math.ceil(len(remainder) * cfg.audit))
    )
    for j, r in enumerate(eligible, 1):
        r["rank"] = j
        r["decision"] = (
            "priority" if j <= k else ("audit" if r["edit"] in sample else "defer")
        )
    for row in rows:
        row["next_draws"] = 128 if row["decision"] in ("priority", "audit") else 0
    return rows


def plan(blocks, cfg):
    if cfg.mode == "measured":
        return []
    return choose([pilot(w, t, cfg) for w in blocks for t in sorted(w.edits)], cfg)


def cost(rows):
    eligible = [r for r in rows if r["decision"] != "unresolved"]

    def sequences(part):
        return len(part) + len({r["window"] for r in part})

    keep = [r for r in eligible if r["next_draws"]]
    # Include the pilot for every original and variant. Further draws do not
    # resolve incompatible grids or repair a missing pilot.
    return dict(
        pilot_rows=64 * sequences(rows),
        extra_rows=128 * sequences(keep),
        all_eligible_extra_rows=128 * sequences(eligible),
        unresolved=len(rows) - len(eligible),
    )


def coverage_interval(total, sampled, hits):
    """Equal-tailed exact 95% set for the number of flags in a finite pool.

    Invert both hypergeometric tails using integer comparisons to 1/40.
    Sampling is without replacement. The set estimates a count, not a probability
    that any specific recommended edit has a biological effect.
    """
    check(0 <= hits <= sampled <= total, "Invalid sample counts")
    den = math.comb(total, sampled)

    def lower(x):
        if not x:
            return 0
        lo, hi = x, total - sampled + x
        while lo < hi:
            m = (lo + hi) // 2
            # P(X>=x) is increasing in m. Start with the first admissible weight.
            i = max(x, sampled - (total - m))
            weight = math.comb(m, i) * math.comb(total - m, sampled - i)
            tail = weight
            while i < min(sampled, m) and tail * 40 < den:
                weight = (
                    weight
                    * (m - i)
                    * (sampled - i)
                    // ((i + 1) * (total - m - sampled + i + 1))
                )
                tail += weight
                i += 1
            if 40 * tail >= den:
                hi = m
            else:
                lo = m + 1
        return lo

    return [lower(hits), total - lower(sampled - hits)]


def audit_summary(rows, checks):
    """Missing audit outcomes widen the exact interval. Unresolved pilots remain separate."""
    pool = [r for r in rows if r["decision"] in ("audit", "defer")]
    sample = [r for r in pool if r["decision"] == "audit"]
    total = len(pool)

    def known(part):
        values = [checks.get(r["edit"]) for r in part]
        return sum(v is True for v in values), sum(v is None for v in values)

    hits, missing = known(sample)
    lo = coverage_interval(total, len(sample), hits)[0]
    hi = coverage_interval(total, len(sample), hits + missing)[1]
    seen, absent = known(pool)
    # Also show logical bounds under the actually available later results.
    return dict(
        pool=total,
        sample=len(sample),
        audited_hits=hits,
        missing=missing,
        low=lo,
        high=hi,
        known_hits=seen,
        remaining_unknown=absent,
        estimate=total * hits / len(sample) if sample and not missing else None,
    )
