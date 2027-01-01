"""Check the sensitivity calculations by independent integer programs and row reconstructions."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from statistics import mean

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from footprint_atlas.data import files
from triage.flags import data, require
from .study import OUT


class Program:
    """Each incomplete molecule must be assigned exactly once to a completed binary pattern."""

    def __init__(self, w, readouts, span):
        grid = w.positions["WT"]
        x = w.measured["WT"]
        pred = w.predictions["WT"][:64]
        self.edges = [(int(r["left"]), int(r["right"])) for r in readouts]
        sites = sorted({p for edge in self.edges for p in edge})
        self.ij = np.asarray(
            [[sites.index(a), sites.index(b)] for a, b in self.edges]
        ).T
        positions = np.searchsorted(grid, sites)
        self.raw = x[:, positions]
        self.forecast = []
        keep = []
        for r, (i, j) in zip(readouts, self.edges, strict=True):
            m, n = np.searchsorted(grid, [i, j])
            a, b = pred[:, m], pred[:, n]
            s = F(int(np.sum(a == b)), 64)
            u, v = int(a.sum()), int(b.sum())
            t = F(u * v + (64 - u) * (64 - v), 64**2)
            require(
                s == F(r["paired"]) and t == F(r["independent"]), "Forecast differs"
            )
            self.forecast.append((s, t))
            if span:
                keep.append((x[:, : m + 1] >= 0).any(1) & (x[:, n:] >= 0).any(1))
            else:
                keep.append(np.ones(len(x), bool))
        self.keep = np.asarray(keep).T
        i, j = self.ij
        known = (self.raw[:, i] >= 0) & (self.raw[:, j] >= 0)
        require(not (known & ~self.keep).any(), "Readability changed")
        self.blank = (~known) & self.keep
        self.n = list(map(int, self.keep.sum(0)))
        self.visible = list(map(int, known.sum(0)))
        self.agree = list(map(int, (known & (self.raw[:, i] == self.raw[:, j])).sum(0)))
        require(
            self.visible == [int(r["readable"]) for r in readouts]
            and self.agree == [int(r["agree"]) for r in readouts],
            "Original counts differ",
        )
        # A variable counts molecules of a given observation pattern assigned
        # to a particular outcome. Keep a representative complete row for each.
        grouped = defaultdict(list)
        self.variants = []
        self.members = []
        for k in np.flatnonzero(self.blank.any(1)):
            grouped[tuple(self.raw[k]), tuple(self.keep[k])].append(k)
        lengths = []
        flags = []
        for (orig, include), ids in grouped.items():
            z = np.asarray(orig)
            chosen = {}
            for q in product((0, 1), repeat=int((z < 0).sum())):
                alt = z.copy()
                alt[alt < 0] = q
                h = tuple((alt[i] == alt[j]) & self.blank[ids[0]])
                chosen[h] = alt
            for h, c in chosen.items():
                self.variants.append((len(lengths), c))
                flags.append(h)
            self.members.append(ids)
            lengths.append(len(ids))
        self.demand = np.array(lengths)
        self.flags = np.array(flags, dtype=int).T
        group = np.zeros((len(lengths), len(flags)), int)
        for k, (row, _) in enumerate(self.variants):
            group[row, k] = 1
        self.matrix = np.vstack([group, self.flags])
        self.cost = (
            np.asarray(
                [
                    4096.0 * float((t - s) / n)
                    for (s, t), n in zip(self.forecast, self.n, strict=True)
                ]
            )
            @ self.flags
        )

    def score(self, extra):
        differences = []
        for (s, t), n, a, b in zip(
            self.forecast, self.n, self.agree, extra, strict=True
        ):
            y = F(a + int(b), n)
            differences.append((s - y) ** 2 - (t - y) ** 2)
        return mean(differences)

    def intervals(self, limit, rounded):
        lo, hi = [], []
        for n, v, a in zip(self.n, self.visible, self.agree, strict=True):
            d = n - v
            bias = [abs(F(z, d) - F(a, v)) if d else 0 for z in range(d + 1)]
            t = max(min(bias), limit) if rounded else limit
            valid = [z for z, x in enumerate(bias) if x <= t]
            lo.append(min(valid))
            hi.append(max(valid))
        return tuple(lo), tuple(hi)

    def solve(self, lo, hi, direction):
        a = np.r_[self.demand, lo]
        b = np.r_[self.demand, hi]
        sol = milp(
            direction * self.cost,
            integrality=np.ones(len(self.cost)),
            bounds=Bounds(0, np.inf),
            constraints=LinearConstraint(self.matrix, a, b),
            options={"mip_rel_gap": 0.0},
        )
        require(sol.success and sol.mip_gap < 1e-8, "Unverified optimum")
        counts = np.rint(sol.x).astype(int)
        require(
            np.all(counts >= 0)
            and np.all(self.matrix @ counts >= a)
            and np.all(self.matrix @ counts <= b),
            "Invalid allocation",
        )
        # Turn each count into an actual distinct row and check every shared call.
        z = self.raw.copy()
        z[z < 0] = 0
        pos = [0] * len(self.members)
        for n, (k, complete) in zip(counts, self.variants, strict=True):
            if n:
                selected = self.members[k][pos[k] : pos[k] + n]
                require(len(selected) == n, "Reused molecule")
                z[selected] = complete
                pos[k] += int(n)
        require(
            pos == list(map(len, self.members))
            and np.all((z == self.raw) | (self.raw < 0))
            and np.isin(z, [0, 1]).all(),
            "Lost a measurement",
        )
        i, j = self.ij
        extra = ((z[:, i] == z[:, j]) & self.blank).sum(0)
        require(np.array_equal(extra, self.flags @ counts), "Reconstruction failed")
        return self.score(extra)


def run():
    pairs = defaultdict(list)
    for r in data(OUT / "original_pairs.csv"):
        if r["depth"] == "64":
            pairs[r["window"]].append(r)
    src = {w.name: w for w in files("archive") if w.name in pairs}
    programs = 0
    for span in (False, True):
        prefix = "span_" if span else ""
        windows = {k: Program(src[k], g, span) for k, g in pairs.items()}
        records = {
            (r["scenario"], r["window"], int(r["left"]), int(r["right"])): r
            for r in data(OUT / (prefix + "assignments.csv"))
        }
        results = {}
        for case in data(OUT / (prefix + "sensitivity.csv")):
            label = case["scenario"]
            limit = F(case["limit"])
            for sign, name in [(1, "minimum"), (-1, "maximum")]:
                values = []
                for k, m in windows.items():
                    counts = tuple(
                        int(records[label, k, i, j][name + "_agree"])
                        for i, j in m.edges
                    )
                    lo, hi = m.intervals(limit, label.endswith("rounded"))
                    expected = m.score(counts)
                    require(
                        m.solve(lo, hi, sign) == expected, "Integer optimum differs"
                    )
                    require(
                        m.solve(counts, counts, 0) == expected,
                        "Cannot reconstruct exact counts",
                    )
                    programs += 2
                    values.append(expected)
                total = mean(values)
                require(
                    f"{float(total * 10000):.9f}" == case[name],
                    "Different combined error",
                )
                if name == "maximum":
                    results[label] = limit, total
        # Enumerate changes of the integer constraint without using breakpoints().
        prior, cross = results["previous"], results["tie"]
        require(prior[1] < 0 <= cross[1], "Wrong crossing")
        all_steps = {
            abs(F(z, n - v) - F(a, v))
            for m in windows.values()
            for n, v, a in zip(m.n, m.visible, m.agree, strict=True)
            for z in range(n - v + 1)
            if n != v
        }
        require(
            cross[0] in all_steps
            and prior[0] == max(x for x in all_steps if x < cross[0]),
            "Skipped attainable bias",
        )
        print(prefix + "verified reversal at", cross[0], flush=True)
    print("Verified", programs, "integer programs including exact reconstructions.")


if __name__ == "__main__":
    run()
