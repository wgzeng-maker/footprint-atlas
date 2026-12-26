"""Can an early simulated change in association predict later draws?"""

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from footprint_atlas import data, design, effects
from footprint_atlas.core import check
from pairing import features, study

OUT = Path(__file__).resolve().with_name("results")
MODELS = ("direct", "scaled", "sites", "original", "combined")
NEAR = 50
RIDGE = 0.01


def extras():
    # Use the compact extra archive, retaining a minimum of three 64-draw
    # sections beyond the original 192. No pilot draw enters this panel.
    from hidden.saved import load, tails

    additional = tails(load())
    keep = {k: q for k, q in additional.items() if len(q[0]) >= effects.DEPTH}
    check(len(keep) == 101 and len({k[0] for k in keep}) == 9, "Extra draw panel")
    return keep


def sources():
    import csv
    import hashlib

    path = study.ROOT / "support" / "provenance" / "recount.csv"
    check(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf",
        "Chromosome labels",
    )
    mapping = {
        r["window"]: r["region"].split(":")[0]
        for r in csv.DictReader(path.read_text().splitlines())
    }
    additional = extras()
    settings = design.Settings()
    counts = Counter()
    for w in data.files("archive"):
        for tag, edits in w.edits.items():
            g = design.grid(w, tag, settings)
            check(
                not g.blocked
                and not g.changed
                and (abs(g.retained[:, None] - edits) > 5).all(),
                "Guard",
            )
            if w.name.startswith("W"):
                x, y = g.rows(w, tag)
                role = "primary" if len(edits) == 1 else "double"
            elif (w.name, tag) in additional:
                x, y = additional.pop((w.name, tag))
                x, y = x[:192, g.wt[g.mask]], y[:192, g.alt[g.mask]]
                role = "extra"
            else:
                continue
            counts[role] += 1
            calls = w.measured["WT"][:, g.wt[g.mask]]
            yield (
                w.name,
                w.key(tag),
                mapping[w.name],
                role,
                len(edits),
                g.retained,
                x,
                y,
                calls,
            )
    check(
        not additional and counts == dict(primary=303, double=8, extra=101),
        "Wrong test sets",
    )


def profile(pos, x, ij):
    i, j = ij
    freq = (x[:64].sum(0) + 1) / 66
    a, b = freq[i], freq[j]
    endpoints = np.column_stack(
        [(a + b) / 2, abs(a - b), a * b, (a - 0.5) ** 2 + (b - 0.5) ** 2]
    )
    csum = np.r_[0, freq.cumsum()]
    close = abs(pos[:, None] - pos) <= 32
    local = (close @ freq) / close.sum(1)
    others = np.column_stack(
        [
            np.full(len(i), freq.mean()),
            (csum[j + 1] - csum[i]) / (j - i + 1),
            (local[i] + local[j]) / 2,
        ]
    )
    return endpoints, others


def design_matrix(pos, x, y, ij, first, d):
    a, c = profile(pos, x, ij)
    b, e = profile(pos, y, ij)
    left = b - a
    blocks = [
        np.column_stack([left, left * a, e - c]),
        left * (first.ref - 0.5)[:, None],
        first.shift[:, None],
    ]
    widths = np.cumsum([3 * v.shape[1] for v in blocks])
    u = np.exp(-d / 80)[:, None]
    v = np.exp(-d / 300)[:, None]
    return np.column_stack(
        [m for block in blocks for m in (block, block * u, block * v)]
    ), tuple(widths)


@dataclass
class Case:
    name: str
    edit: str
    chrom: str
    role: str
    substitutions: int
    positions: np.ndarray
    ij: tuple
    d: np.ndarray
    counts: features.Counts
    n: int
    pilot: effects.Section
    truth: effects.Evidence
    x: np.ndarray
    widths: tuple

    def masks(self):
        main = self.d >= NEAR
        yield self.role, main
        if self.role == "primary":
            yield "close", ~main
            yield "short", main & (self.d < 150)
            yield "medium", (self.d >= 150) & (self.d < 300)
            yield "long", self.d >= 300
            yield "recorded", main & self.counts.use
        elif self.role == "extra" and self.substitutions == 1:
            yield "extra_single", main


def make(name, edit, chrom, role, subs, pos, x, y, calls):
    ij = np.triu_indices(len(pos), 1)
    d = pos[ij[1]] - pos[ij[0]]
    check(
        x.shape == y.shape == (192, len(pos)) and np.any(d >= NEAR),
        "Three prediction batches",
    )
    pilot, truth = effects.split(x, y, ij)
    measure = features.empirical(calls, ij)
    matrix, widths = design_matrix(pos, x, y, ij, pilot, d)
    return Case(
        name,
        edit,
        chrom,
        role,
        subs,
        pos,
        ij,
        d,
        measure,
        len(calls),
        pilot,
        truth,
        matrix,
        widths,
    )


def fit(cases, held):
    # Each region has equal weight. An edit has equal mass inside its region
    # before downweighting pairs that seldom yield informative comparisons.
    train = [c for c in cases if c.chrom != held and c.role == "primary"]
    sizes = Counter(c.name for c in train)
    check(len(sizes) > 0 and len({c.chrom for c in train}) == 1, "Training split")
    p = train[0].x.shape[1]
    gram = np.zeros((p, p))
    rhs = np.zeros(p)
    total = 0.0
    for c in train:
        m = c.d >= NEAR
        x = c.x[m]
        denom = sizes[c.name] * len(x)
        w = c.truth.weight[m] / denom
        gram += (x.T * w) @ x
        rhs += x.T @ c.truth.linear[m] / (2 * denom)
        total += float(w.sum())
    check(
        total > 0 and np.isfinite(gram).all() and np.isfinite(rhs).all(),
        "No information",
    )
    gram /= total
    rhs /= total
    widths = train[0].widths
    idx = widths[1]
    scale = (
        float(np.clip(rhs[idx] / gram[idx, idx], 0, 1)) if gram[idx, idx] > 0 else 0.0
    )
    betas = {}
    for label, k in zip(MODELS[2:], widths, strict=True):
        # Ridge on columns normalized by weighted root mean square is
        # equivalent to this penalty on the unscaled coefficients.
        v = gram[:k, :k].copy()
        diag = np.diag_indices(k)
        v[diag] += np.where(v[diag] > 0, RIDGE * v[diag], 1.0)
        betas[label] = np.linalg.solve(v, rhs[:k])
    return dict(scaled=scale, **betas)


def predict(c, params):
    forecasts = dict(direct=c.pilot.shift, scaled=c.pilot.shift * params["scaled"])
    for label in MODELS[2:]:
        beta = params[label]
        forecasts[label] = np.clip(c.x[:, : len(beta)] @ beta, -1, 1)
    return forecasts


def candidates(case, forecast):
    select = np.flatnonzero(case.d >= NEAR)
    k = select[np.argmax(np.abs(case.pilot.d[select]))]
    h = int(case.pilot.h[k])
    d = int(case.pilot.d[k])
    out = dict(
        window=case.name,
        edit=case.edit,
        chrom=case.chrom,
        role=case.role,
        candidates=len(select),
        left=None,
        right=None,
        initial=None,
        positions=len(case.positions),
        total=case.n,
        joint=None,
        coverage=None,
        weight=None,
        aligned=None,
        signal=None,
        **{m: None for m in MODELS},
    )
    if not d:
        return out
    i, j = case.ij
    out.update(
        left=int(case.positions[i[k]]),
        right=int(case.positions[j[k]]),
        initial=d / h,
        joint=int(case.counts.reads[k]),
        coverage=int(case.counts.use[k]),
        weight=float(case.truth.weight[k]),
        aligned=float(np.sign(d) * case.truth.linear[k] / 2),
        signal=float(case.truth.squared[k]),
        **{m: float(forecast[m][k]) for m in MODELS},
    )
    return out


def measure(case, forecasts):
    for scope, mask in case.masks():
        if not mask.any():
            continue
        out = dict(
            window=case.name,
            edit=case.edit,
            chrom=case.chrom,
            view=scope,
            positions=len(case.positions),
            pairs=int(mask.sum()),
            positive=int(np.count_nonzero(case.truth.weight[mask])),
            signal=float(case.truth.squared[mask].mean()),
            weight=float(case.truth.weight[mask].mean()),
        )
        for k, v in forecasts.items():
            out[k] = float(case.truth.gain(v)[mask].mean())
        yield out
