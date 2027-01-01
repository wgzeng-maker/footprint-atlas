"""A 16-row pilot for individual shifts or complete replacement groups.

There is no inference here. Only the follow-up function can score later rows.
Every original is charged once per stage, and audit capacity is reserved first.
"""

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from fractions import Fraction as F
from random import Random

import numpy as np
from .core import check
from . import design, letter_scan, pairs, pair_repeat


@dataclass(frozen=True)
class Options:
    unit: str = "edit"
    percent: int = 75
    audit: int = 0
    seed: int = 8129
    guard: int = 5
    shared: bool = False
    panel: str = "input"

    def __post_init__(self):
        check(self.unit in ("edit", "base"), "Select edit or base")
        check(
            self.panel in ("input", "R", "W"),
            "Select an archive cohort or supplied data",
        )
        check(
            type(self.percent) is int and 1 <= self.percent <= 100,
            "Use an integer budget percent from 1 to 100",
        )
        check(
            type(self.audit) is int and self.audit >= 0, "Use a nonnegative audit count"
        )
        check(type(self.seed) is int, "Use an integer seed")
        check(
            type(self.guard) is int and -1 <= self.guard <= 1024,
            "Use a guard from -1 to 1024",
        )

    @property
    def baseline(self):
        return 192 if self.unit == "base" else 128

    @property
    def increment(self):
        return 176 if self.unit == "base" else 128

    @property
    def check_start(self):
        return 64 if self.unit == "base" or self.panel != "input" else 16


def _groups(w):
    by = defaultdict(list)
    for t, ps in sorted(w.edits.items()):
        if len(ps) == 1:
            by[int(ps[0])].append(t)
    for site, tags in sorted(by.items()):
        if not w.archive_original:
            alleles = [w.alleles.get(k) for k in tags]
            check(
                all(
                    z
                    and len(z) == 1
                    and z[0][0] == site
                    and z[0][1] in ("A", "C", "G", "T")
                    for z in alleles
                ),
                "Unverified substitution",
            )
            check(
                len({z[0][1] for z in alleles}) == len(alleles),
                "Duplicate alternative. Keep replicates separate",
            )
        check(len(tags) <= 3, "More than three alternatives at one base")
        yield site, tags


def _rows(w, tag, sites, sl):
    return [
        w.predictions[k][sl][:, np.searchsorted(w.positions[k], sites)]
        for k in ("WT", tag)
    ]


def _trial(w, site, t, group, cfg):
    good, _, changed = letter_scan.grid(w, site, ["WT", *group], cfg.guard)
    row = dict(
        window=w.name,
        site=site,
        version=t,
        edit=w.key(t),
        grid_changed=bool(changed),
        sites=len(good),
        signature=design.signature(w, t, 16),
        decision="unresolved",
        rank=None,
        reason="",
        position=None,
        peak16=None,
        mean=None,
    )
    if changed and not cfg.shared:
        return dict(row, reason="grid_changed")
    if len(good) < 2:
        return dict(row, reason="few_sites")
    x, y = _rows(w, t, good, slice(16))
    if min(len(x), len(y)) < 16:
        return dict(row, reason="few_draws")
    if min(x.min(), y.min()) < 0:
        return dict(row, reason="missing_pilot_calls")
    diff = np.abs(y.sum(0, dtype=np.int64) - x.sum(0, dtype=np.int64))
    j = int(diff.argmax())
    return dict(
        row,
        decision="eligible",
        position=good[j],
        peak16=int(diff[j]),
        mean=str(F(int(diff.sum()), 16 * len(diff))),
    )


def key(r):
    return -r["peak16"], -F(r["mean"]), r["window"], r["site"], r["version"]


def audit_cost(hist, n, unused_windows):
    """Safe upper bound on extra sequences for ANY sample of n deferred units."""
    remain = n
    edits = 0
    for size in (3, 2, 1):
        k = min(remain, hist[size])
        remain -= k
        edits += size * k
    check(not remain, "Too few eligible units to audit")
    return edits + min(n, unused_windows)


def allocate(units, capacity, audit, seed):
    """Longest priority prefix with room for an audit of known size."""
    available = {unit[0]["window"] for unit in units}
    counts = Counter(map(len, units))
    seen = set()
    cost = 0
    k = 0
    reserve = audit_cost(counts, audit, len(available))
    check(reserve <= capacity, "Insufficient budget for this audit size")
    for j, group in enumerate(units[: len(units) - audit]):
        w = group[0]["window"]
        new = cost + len(group) + int(w not in seen)
        counts[len(group)] -= 1
        left = audit_cost(
            counts, audit, len(available) - len(seen) - int(w not in seen)
        )
        if new + left > capacity:
            break
        cost, reserve = new, left
        seen.add(w)
        k = j + 1
    sampled = set(Random(seed).sample(range(k, len(units)), audit))
    for j, group in enumerate(units):
        for r in group:
            r["rank"] = j + 1
            r["decision"] = (
                "priority" if j < k else "audit" if j in sampled else "defer"
            )
    return k, cost, reserve


def plan(blocks, cfg):
    records = []
    units = []
    for w in blocks:
        for site, tags in _groups(w):
            g = [
                _trial(w, site, t, tags if cfg.unit == "base" else [t], cfg)
                for t in tags
            ]
            eligible = [r for r in g if r["decision"] == "eligible"]
            if cfg.unit == "base":
                if len(g) == len(eligible):
                    units.append(g)
                else:
                    for r in eligible:
                        r.update(decision="unresolved", reason="incomplete_group")
            else:
                units.extend([[r] for r in eligible])
            records.extend(g)
    check(records, "No single substitutions in this panel")
    units.sort(key=lambda g: min(map(key, g)))
    n = len(records) + len({r["window"] for r in records})
    full = cfg.baseline * n
    pilot = 16 * n
    limit = full * cfg.percent // 100
    check(limit >= pilot, "This budget cannot cover the initial 16 draws per sequence")
    priority, initial, reserve = allocate(
        units, (limit - pilot) // cfg.increment, cfg.audit, cfg.seed
    )
    records.sort(
        key=lambda r: (
            r["rank"] is None,
            r["rank"],
            r["window"],
            r["site"],
            r["version"],
        )
    )
    selected = [r for r in records if requested(r)]
    follow = (len(selected) + len({r["window"] for r in selected})) * cfg.increment
    check(pilot + follow <= limit, "Budget exceeded")
    cost = dict(
        pilot=pilot,
        follow=follow,
        total=pilot + follow,
        full=full,
        cap=limit,
        priority=priority,
        priority_rows=initial * cfg.increment,
        audit_reserved=reserve * cfg.increment,
        audited=cfg.audit,
        eligible_units=len(units),
        unresolved=sum(r["decision"] == "unresolved" for r in records),
        substitutions=len(records),
        advanced=len(selected),
        bases=len(by_base(records)),
        skipped_multiple=sum(len(w.edits) for w in blocks) - len(records),
    )
    return dict(
        options=asdict(cfg),
        records=records,
        cost=cost,
        increment=cfg.increment,
        check_start=cfg.check_start,
    )


def by_base(records):
    groups = defaultdict(list)
    for r in records:
        groups[r["window"], r["site"]].append(r)
    return groups


def requested(r):
    return r["decision"] in ("priority", "audit")


def assignments(plan):
    """An explicit list of original and edited sequences requiring follow-up."""
    grouped = defaultdict(list)
    for r in plan["records"]:
        if requested(r):
            grouped[r["window"]].append(r)
    for window, g in sorted(grouped.items()):
        for version, reason in [
            ("WT", "shared_original"),
            *((r["version"], r["decision"]) for r in g),
        ]:
            yield dict(
                window=window,
                version=version,
                reason=reason,
                already=16,
                additional=plan["increment"],
                target=16 + plan["increment"],
            )


def _held(x, y, sites):
    """Both later 64-draw blocks must pass. The selected conditional tests are directional."""
    if min(len(x), len(y)) < 128:
        return dict(check="few_draws")
    if min(x.min(), y.min()) < 0:
        return dict(check="missing_calls")
    ij = np.triu_indices(len(sites), 1)
    stats = []
    changes = []
    for s in (slice(64), slice(64, 128)):
        a, b = [pairs.counts(z[s], ij) for z in (x, y)]
        changes.append((b - a)[:, [0, 3]].sum(1))
        stats.append(pair_repeat.measure(a, b, "within", 10))
    u, v = changes
    good = (np.sign(u) == np.sign(v)) & (np.minimum(abs(u), abs(v)) >= 7)
    r = dict(check="complete", pair10=bool(good.any()), flagged_pairs=int(good.sum()))
    if r["pair10"]:
        best = np.where(good, np.minimum(abs(u), abs(v)), 0)
        ids = np.flatnonzero(best == best.max())
        j = ids[np.argmax(abs(u[ids] + v[ids]))]
        r.update(
            left=sites[ij[0][j]],
            right=sites[ij[1][j]],
            first=int(u[j]),
            second=int(v[j]),
        )
    for name, a, b in [("within_bc", *stats), ("within_cb", *reversed(stats))]:
        j = a.choose(16)
        r[name] = bool(
            j is not None
            and b.support[j] >= 16
            and b.stage[j] >= 2
            and a.delta[j] * b.delta[j] > 0
        )
        if j is not None:
            r[name + "_left"] = sites[ij[0][j]]
            r[name + "_right"] = sites[ij[1][j]]
    return r


def evaluate(blocks, plan, replay):
    cfg = Options(**plan["options"])
    panel = {w.name: w for w in blocks}
    start = cfg.check_start
    groups = by_base(plan["records"])
    results = []
    for r in plan["records"]:
        name, site, t = r["window"], r["site"], r["version"]
        row = dict(edit=r["edit"], window=name, site=site, decision=r["decision"])
        if r["decision"] == "unresolved" or not (replay or requested(r)):
            results.append(
                dict(
                    row,
                    check="unresolved" if r["decision"] == "unresolved" else "withheld",
                )
            )
            continue
        w = panel[name]
        tags = [z["version"] for z in groups[name, site]] if cfg.unit == "base" else [t]
        sites = letter_scan.grid(w, site, ["WT", *tags], cfg.guard)[0]
        x, y = _rows(w, t, sites, slice(start, start + 128))
        results.append(dict(row, **_held(x, y, sites)))
    return results


def audits(plan, checks):
    cohort = plan["options"]["unit"]
    units = defaultdict(list)
    for r, z in zip(plan["records"], checks, strict=True):
        if r["decision"] != "unresolved":
            units[r["rank"]].append(z)
    out = []
    for target in ("pair10", "within_bc", "within_cb"):
        decisions = []
        labels = {}
        for rank, g in units.items():
            decision = g[0]["decision"]
            decisions.append(dict(edit=rank, decision=decision))
            values = [t.get(target) for t in g]
            labels[rank] = True if any(values) else None if None in values else False
        out.append(
            dict(unit=cohort, target=target, **design.audit_summary(decisions, labels))
        )
    return out


def letter_audit(plan, lookup):
    """Count repeated replacement contrasts per nonpriority base.

    With only one alternative, a base cannot yield a two-alternative contrast.
    Include such bases in the pool because they, too, could enter the audit.
    """
    units = []
    labels = {}
    for key, g in by_base(plan["records"]).items():
        row = g[0]
        if row["decision"] == "unresolved":
            continue
        units.append(dict(edit=key, decision=row["decision"]))
        state = lookup[key]["result"]
        if len(g) == 1:
            labels[key] = False
        elif state in ("repeated", "weak", "failed"):
            labels[key] = state == "repeated"
        else:
            labels[key] = None
    return dict(unit="base", target="letters", **design.audit_summary(units, labels))


def letter_map(blocks, plan, replay):
    """Show the funded pairs only. Even full replays keep the map separate from missed hits."""
    from dataclasses import replace

    opts = Options(**plan["options"])
    check(opts.unit == "base", "Letter maps require complete base follow-up")
    groups = by_base(plan["records"])
    panels = []
    for w in blocks:
        take = set()
        for site, tags in _groups(w):
            decision = groups[w.name, site][0]["decision"]
            if decision in ("audit", "priority") or (replay and decision == "defer"):
                take.update(["WT", *tags])
        panels.append(
            replace(
                w,
                predictions={
                    k: x[: 192 if k in take else 16] for k, x in w.predictions.items()
                },
            )
        )
    doc = letter_scan.screen(
        panels, guard=opts.guard, shared=opts.shared, include_reserve=False
    )
    doc["label"] += " · Funded comparisons only"
    lookup = {}
    for row in doc["rows"]:
        key = (row["window"], row["site"])
        g = groups[key]
        decision = g[0]["decision"]
        if decision == "unresolved" or decision == "defer" and not replay:
            lookup[key] = dict(
                result="unresolved" if decision == "unresolved" else "withheld"
            )
        else:
            lookup[key] = dict(result=row["status"])
            if row.get("lead"):
                lookup[key].update(
                    left=row["lead"][0],
                    right=row["lead"][1],
                    first=row["contrast"][0],
                    other=row["contrast"][1],
                )
        if decision in ("defer", "unresolved"):
            for k in ("blocks", "rank", "rank_lead", "lead", "contrast"):
                row.pop(k, None)
            row.update(pairs=0, depths=[min(16, n) for n in row["depths"]])
            if len(g) > 1:
                row["status"] = "deferred" if decision == "defer" else "unresolved"
    visible = {r["window"] for r in doc["rows"] if r.get("blocks")}
    doc["reference"] = {w: x for w, x in doc["reference"].items() if w in visible}
    return doc, lookup


def bases(plan, lookup=None):
    for (w, p), g in sorted(by_base(plan["records"]).items()):
        selected = sum(requested(r) for r in g)
        status = (
            "single"
            if len(g) == 1
            else "full"
            if selected == len(g)
            else "partial"
            if selected
            else "none"
        )
        row = dict(
            window=w,
            site=p,
            versions="|".join(sorted(r["version"] for r in g)),
            substitutions=len(g),
            advanced=selected,
            unresolved=sum(r["decision"] == "unresolved" for r in g),
            coverage=status,
        )
        if lookup:
            row.update(lookup[w, p])
        yield row
