"""Original, lead substitution and displaced control on a common site grid."""

from itertools import combinations, permutations
from dataclasses import dataclass
import argparse
import numpy as np

from activation.tables import table
from footprint_atlas import data, effects
from footprint_atlas.core import check
from pairing import features, study
from . import compare, design

HALF = 6 * effects.BLOCK
DENOMINATOR = 720 * effects.BLOCK**6
IDS = tuple(combinations(range(6), 2))
L, R = np.asarray(IDS).T
# Order matters between versions. The two orders within each pair are
# already included by together(). 90 choices x 8 internal orders = 720.
ASSIGN = tuple(
    (i, j, k)
    for i, j, k in permutations(range(len(IDS)), 3)
    if len(set(IDS[i] + IDS[j] + IDS[k])) == 6
)


@dataclass(frozen=True)
class Matched:
    lead: np.ndarray
    outside: np.ndarray
    weight: np.ndarray

    def cross(self, other):
        # Half products fit in int64. Their products across halves may not.
        def combine(a, b):
            return (a / DENOMINATOR) * (b / DENOMINATOR)

        return Matched(
            combine(self.lead, other.lead),
            combine(self.outside, other.outside),
            combine(self.weight, other.weight),
        )


def aligned(w, a, o):
    """Each input has dimensions 4 cells x 6 seed blocks x P site pairs."""
    tw, uw = effects.together(w, L, R)
    ta, ua = effects.together(a, L, R)
    to, uo = effects.together(o, L, R)
    vw, va, vo = tw + uw, ta + ua, to + uo
    lead, other, h = np.zeros((3, w.shape[-1]), dtype=np.int64)
    for i, j, k in ASSIGN:
        original = tw[i] * va[j] * vo[k]
        lead += ta[j] * vw[i] * vo[k] - original
        other += to[k] * vw[i] * va[j] - original
        h += vw[i] * va[j] * vo[k]
    check(
        (abs(lead) <= h).all() and (abs(other) <= h).all() and (h <= DENOMINATOR).all(),
        "Six-block products",
    )
    return Matched(lead, other, h)


def both(x, y, z, ij):
    check(x.shape == y.shape == z.shape and len(x) == 2 * HALF, "Matched design depth")

    def section(s):
        return aligned(*(effects.tables(q[s : s + HALF], ij, 6) for q in (x, y, z)))

    return section(0).cross(section(HALF))


def measure(w, r, chrom, unique):
    pos = w.positions["WT"]
    x, y, z = (w.predictions[t] for t in ("WT", r["A"], r["outside"]))
    check(
        all(np.array_equal(w.positions[t], pos) for t in (r["A"], r["outside"]))
        and not w.uncertain,
        "Changed call grid",
    )
    a = w.edits[r["A"]][0]
    b = w.edits[r["outside"]][0]
    nearest = np.minimum(abs(pos - a), abs(pos - b))
    i, j = ij = np.triu_indices(len(pos), 1)
    far = pos[j] - pos[i] >= compare.NEAR
    perf = both(x, y, z, ij)
    original = features.empirical(w.measured["WT"], ij)
    for guard, recorded in ((5, False), (25, False), (50, False), (5, True)):
        keep = nearest > guard
        use = far & keep[i] & keep[j]
        if recorded:
            use &= original.use
        check(use.any(), "No pairs")
        yield dict(
            window=w.name,
            chrom=chrom,
            panel=r["panel"],
            design=r["design"],
            unique=int(unique),
            clean=1 - int(r["context_changed"]),
            guard=guard,
            recorded=int(recorded),
            positions=len(pos),
            retained=int(keep.sum()),
            represented=len(np.unique([i[use], j[use]])),
            eligible=int(far.sum()),
            pairs=int(use.sum()),
            positive=int(np.count_nonzero(perf.weight[use])),
            **{
                key: float(getattr(perf, key)[use].mean()) * 1e12
                for key in ("lead", "outside", "weight")
            },
        )


def summarize(rows, scope):
    chrom = np.array([r["chrom"] for r in rows])
    w, a, b = (
        np.array([r[key] for r in rows]) for key in ("weight", "lead", "outside")
    )
    check(
        min(w) > 0 and set(chrom) == set(study.CHROMS), "Panel weights or chromosomes"
    )
    take = study.stratified(chrom)
    d = (a - b) * 1e4
    value = d.sum() / w.sum()
    delete = (d.sum() - d) / (w.sum() - w)
    lo, hi = np.quantile(d[take].sum(axis=1) / w[take].sum(axis=1), [0.025, 0.975])
    parts = {c: float(d[chrom == c].sum() / w[chrom == c].sum()) for c in study.CHROMS}
    first = rows[0]
    return dict(
        panel=first["panel"],
        scope=scope,
        guard=first["guard"],
        recorded=first["recorded"],
        windows=len(rows),
        **{
            k: sum(r[k] for r in rows)
            for k in (
                "positions",
                "retained",
                "represented",
                "eligible",
                "pairs",
                "positive",
            )
        },
        lead=float(1e4 * a.sum() / w.sum()),
        outside=float(1e4 * b.sum() / w.sum()),
        difference=float(value),
        low=float(lo),
        high=float(hi),
        **parts,
        leave_low=float(min(delete)),
        leave_high=float(max(delete)),
        wins=int((d > 0).sum()),
        passes=int(lo > 0 and min(delete) > 0 and min(parts.values()) > 0),
    )


def run():
    assigned = design.load()
    membership = [r["window"] for r in assigned]
    windows = {w.name: w for w in data.files("archive")}
    chrom = {r["window"]: r["region"].split(":")[0] for r in design.assignments()}
    raw = []
    for r in assigned:
        n = r["window"]
        raw.extend(measure(windows[n], r, chrom[n], membership.count(n) == 1))
    summaries = []
    for panel in design.PANELS.values():
        for scope in ("clean", "all", "unique_clean", "unique_all"):
            for guard, recorded in [(5, 0), (25, 0), (50, 0), (5, 1)]:
                subset = [
                    r
                    for r in raw
                    if r["panel"] == panel
                    and r["guard"] == guard
                    and r["recorded"] == recorded
                    and (not scope.endswith("clean") or r["clean"])
                    and (not scope.startswith("unique") or r["unique"])
                ]
                summaries.append(summarize(subset, scope))
    return raw, summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw, summaries = run()
    table("matched_regions", raw, args.write, directory=compare.OUT)
    table("matched", summaries, args.write, directory=compare.OUT)
    for r in summaries:
        if r["scope"] == "clean" or (r["guard"] == 5 and r["recorded"] == 0):
            print(
                r["panel"],
                r["scope"],
                r["guard"],
                r["recorded"],
                r["windows"],
                " ".join(
                    f"{r[k]:.3f}"
                    for k in (
                        "lead",
                        "outside",
                        "difference",
                        "low",
                        "high",
                        "chr8",
                        "chr16",
                        "leave_low",
                    )
                ),
                r["wins"],
                r["passes"],
            )


if __name__ == "__main__":
    main()
