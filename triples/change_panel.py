"""Repeated three-position predictions across substitutions, using disjoint seeds."""

from collections import Counter
from dataclasses import dataclass
import numpy as np
from footprint_atlas import triple_change as tc, triple_scan as scan
from footprint_atlas.core import check
from pairing.study import CHROMS
from .study import compare

VIEWS = ("sets", "blocks")
MODES = ("zero", "raw", "rank", "pairs", "full")
CONTRASTS = (
    ("pairs", "full"),
    ("zero", "full"),
    ("zero", "pairs"),
    ("zero", "raw"),
    ("zero", "rank"),
)
BASE = (
    "a",
    "b",
    "c",
    "ab",
    "ac",
    "bc",
    "a2",
    "b2",
    "c2",
    "abc",
    "rab",
    "rac",
    "rbc",
    "rest_ab",
    "rest_ac",
    "rest_bc",
    "first",
    "middle",
    "last",
    "rho_product",
)
COLUMNS = (*BASE, "score", "raw", "direction")


def lower(x):
    """Functions of only the marginal site and pair frequencies on 64 draws."""

    def moment(ids):
        return (2 / 64) * np.sum(x[list(ids)], axis=0, dtype=float) - 1.0

    a = moment([4, 5, 6, 7])
    b = moment([2, 3, 6, 7])
    c = moment([1, 3, 5, 7])
    ab = moment([0, 1, 6, 7])
    ac = moment([0, 2, 5, 7])
    bc = moment([0, 3, 4, 7])

    def rho(left, right, both):
        sd = np.sqrt((1 - left**2) * (1 - right**2))
        return np.divide(both - left * right, sd, out=np.zeros_like(sd), where=sd > 0)

    r, s, t = rho(a, b, ab), rho(a, c, ac), rho(b, c, bc)
    return np.stack(
        [
            a,
            b,
            c,
            ab,
            ac,
            bc,
            a * a,
            b * b,
            c * c,
            a * b * c,
            r,
            s,
            t,
            r * c,
            s * b,
            t * a,
            a * r * s,
            b * r * t,
            c * s * t,
            r * s * t,
        ]
    )


def halves(counts):
    return {
        "sets": [tc.counts_of_four(v.sum(axis=0)) for v in counts[1:]],
        "blocks": [tc.allocations(v) for v in counts[1:]],
    }


@dataclass
class Window:
    name: str
    chrom: str
    band: str
    view: str
    edits: int
    contributing: int
    triples: int
    informative: int
    numerator: int
    denominator: int
    gram: np.ndarray
    target: np.ndarray


class Accumulate:
    def __init__(self):
        self.words = 0
        self.active = 0
        self.signed = 0
        self.total = 0
        self.edits = set()
        self.contributing = set()
        self.g = np.zeros((len(COLUMNS), len(COLUMNS)))
        self.b = np.zeros(len(COLUMNS))

    def add(self, edit, x, a, b, ok):
        self.edits.add(edit)
        self.words += int(ok.sum())
        high = a + b
        test = ok & (high > 0)
        self.active += int(test.sum())
        if not test.any():
            return
        self.contributing.add(edit)
        weight = high[test]
        count = (a - b)[test]
        y = x[:, test]
        self.total += int(weight.sum())
        self.signed += int(y[-1].astype(np.int64) @ count)
        self.g += (y * weight) @ y.T
        self.b += y @ count

    def finalize(self, name, chrom, band, view):
        norm = max(1, self.total)
        return Window(
            name,
            chrom,
            band,
            view,
            len(self.edits),
            len(self.contributing),
            self.words,
            self.active,
            self.signed,
            self.total,
            self.g / norm,
            self.b / norm,
        )


class Panel:
    def __init__(self):
        self.totals = {(b, v): Accumulate() for b in scan.BANDS for v in VIEWS}

    def reference(self, idx, gap, wt, blocks):
        self.wt = halves(blocks)
        self.base = lower(wt)
        self.gap = gap
        check(np.array_equal(blocks[0].sum(axis=0), wt), "Pilot cells changed")

    def edit(self, v, edited, rank, raw, blocks):
        check(np.array_equal(blocks[0].sum(axis=0), edited), "Pilot cells changed")
        held = halves(blocks)
        x = np.vstack((lower(edited) - self.base, rank, raw, np.sign(rank)))
        for mode in VIEWS:
            a, b = tc.outcome(self.wt[mode], held[mode])
            for group, ok in self.gap.items():
                self.totals[group, mode].add(v, x, a, b, ok)

    def collect(self, region, chrom):
        return [x.finalize(region, chrom, b, v) for (b, v), x in self.totals.items()]


def fit(items):
    """Antisymmetric regression with a zero-change reference."""
    check(
        items and all(x.name.startswith("W") for x in items),
        "Missing W training region",
    )
    g = np.mean([t.gram for t in items], axis=0)
    b = np.mean([t.target for t in items], axis=0)
    p = len(COLUMNS)
    methods = {m: np.zeros(p) for m in MODES}
    methods["raw"][-2] = 1.0
    for mode, ix in (
        ("rank", [len(BASE)]),
        ("pairs", range(len(BASE))),
        ("full", range(len(BASE) + 1)),
    ):
        use = np.array([j for j in ix if g[j, j] > 1e-12], dtype=int)
        scale = np.sqrt(g[use, use])
        mat = g[np.ix_(use, use)] / np.outer(scale, scale)
        methods[mode][use] = (
            np.linalg.solve(mat + 0.001 * np.eye(len(use)), b[use] / scale) / scale
        )
    return methods


def evaluate(items):
    slopes = []
    windows = []
    for band in scan.BANDS:
        for view in VIEWS:
            select = [t for t in items if t.band == band and t.view == view]
            for chrom in CHROMS:
                train = [
                    t
                    for t in select
                    if t.name.startswith("W") and t.chrom != chrom and t.denominator
                ]
                coefs = fit(train)
                for name, model in coefs.items():
                    slopes.append(
                        dict(
                            band=band,
                            view=view,
                            chrom=chrom,
                            n=len(train),
                            model=name,
                            **{
                                k: float(w) for k, w in zip(COLUMNS, model, strict=True)
                            },
                        )
                    )
                for r in select:
                    if r.chrom != chrom:
                        continue
                    scores = {
                        name: float(1 - 2 * model @ r.target + model @ r.gram @ model)
                        if r.denominator
                        else None
                        for name, model in coefs.items()
                    }
                    windows.append(
                        dict(
                            band=band,
                            view=view,
                            window=r.name,
                            chrom=r.chrom,
                            edits=r.edits,
                            contributing=r.contributing,
                            triples=r.triples,
                            informative=r.informative,
                            signed=r.numerator,
                            total=r.denominator,
                            direction=0.5 * (1 + r.numerator / r.denominator)
                            if r.denominator
                            else None,
                            **scores,
                        )
                    )
    return windows, slopes


def summaries(results):
    for panel in ("W", "R"):
        for band in scan.BANDS:
            for view in VIEWS:
                allrows = [
                    r
                    for r in results
                    if r["window"].startswith(panel)
                    and r["band"] == band
                    and r["view"] == view
                ]
                group = [r for r in allrows if r["total"] > 0]
                if not group:
                    continue
                chrom = np.array([r["chrom"] for r in group])
                counts = {
                    k: sum(r[k] for r in allrows)
                    for k in ("edits", "contributing", "triples", "informative")
                }
                for base, alt in (*CONTRASTS, ("half", "direction")):
                    if alt == "direction":
                        a = np.array([r["direction"] for r in group])
                        b = np.full(len(group), 0.5)
                    else:
                        a = np.array([r[base] for r in group])
                        b = np.array([r[alt] for r in group])
                    props = compare(a, b, chrom)
                    if alt == "direction":
                        props["baseline"], props["augmented"] = (
                            props["augmented"],
                            props["baseline"],
                        )
                        props["relative"] = None
                    yield dict(
                        panel=panel,
                        band=band,
                        view=view,
                        base=base,
                        add=alt,
                        **counts,
                        **props,
                    )


def flat(x, limit):
    """Aggregate counts only. No row IDs or sample order."""
    out = {k: s for k, s in x.items() if k != "example"}
    e = x["example"]
    guts = dict(selected=int(e is not None))
    for group in (
        "sites",
        "original",
        "edited",
        "rank",
        "raw",
        "delta",
        "support",
        "tails",
    ):
        vals = (e or {}).get(group)
        if group in ("original", "edited"):
            vals = [z for batch in vals for z in batch] if vals else None
        guts[group] = (
            "|".join(f"{z:.12g}" if isinstance(z, float) else str(z) for z in vals)
            if vals
            else None
        )
    for flag in ("direction", "repeat", "bound", "minimum"):
        guts[flag] = e[flag] if e is not None else None
    for key in ("bound", "minimum"):
        guts[key + "_pass"] = int(
            e is not None and e[key] is not None and e[key] <= limit
        )
        if guts[key] is not None:
            # Tiny positive attainable probabilities must never print as zero.
            guts[key] = f"{guts[key]:.12g}"
    obs = e["observed"] if e is not None else None
    return dict(
        **out,
        **guts,
        measured=obs["n"] if obs else None,
        complete=obs["complete"] if obs else None,
    )


def selections(rows):
    for group in ("W", "R", "all"):
        for band in scan.BANDS:
            records = [
                r
                for r in rows
                if (group == "all" or r["window"].startswith(group))
                and r["band"] == band
            ]
            active = [r for r in records if r["selected"]]

            def counts(t):
                return sum(int(r[t]) for r in active)

            signs = Counter()
            first = []
            later = []
            for r in active:
                a, b, c = map(float, r["rank"].split("|"))
                s = 1.0 if a > 0 else -1.0
                signs["A"] += int(b * s > 0)
                signs["B"] += int(c * s > 0)
                first.append(a * s)
                later.append(0.5 * (b + c) * s)
            yield dict(
                panel=group,
                band=band,
                edits=len(records),
                selected=len(active),
                triples=sum(r["triples"] for r in records),
                tied=sum(r["tied"] for r in records),
                first=signs["A"],
                second=signs["B"],
                repeat=counts("repeat"),
                attainable=counts("minimum_pass"),
                passed=counts("bound_pass"),
                pilot=float(np.mean(first)) if first else None,
                later=float(np.mean(later)) if later else None,
                complete=sum(r["complete"] >= 20 for r in active),
            )
