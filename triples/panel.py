"""Batch all triples and fit lower-order controls on the opposite chromosome."""

from collections import Counter
from dataclasses import dataclass
import csv
from hashlib import sha256
from math import comb
from pathlib import Path

import numpy as np
from footprint_atlas import triples as tr, data
from footprint_atlas.core import check
from pairing.study import CHROMS, Moments, coefficients
from .features import columns, pair_map

ROOT = Path(__file__).resolve().parents[1]
SEED = 9172131
DRAW = 1024
BANDS = ("far", "short")


@dataclass
class Region:
    window: str
    chrom: str
    pos: np.ndarray
    simulated: np.ndarray
    measured: np.ndarray


def inputs():
    src = ROOT / "support" / "provenance" / "recount.csv"
    check(
        sha256(src.read_bytes()).hexdigest()
        == "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf",
        "Chromosome map mismatch",
    )
    with src.open(encoding="ascii", newline="") as f:
        chrom = {d["window"]: d["region"].split(":")[0] for d in csv.DictReader(f)}
    out = []
    for w in data.files("archive"):
        d = w.predictions["WT"]
        check(len(d) == 192, "Wrong simulation depth")
        if w.name in ("R00", "R01"):
            d = d[48:]
        out.append(
            Region(w.name, chrom[w.name], w.positions["WT"], d, w.measured["WT"])
        )
    check(
        len(out) == len(chrom) == 110 and all(r.chrom in CHROMS for r in out),
        "Window inventory",
    )
    check(sum(comb(len(w.pos), 3) for w in out) == 15244690, "Wrong site grid")
    return sorted(out, key=lambda w: w.window)


@dataclass
class Batch:
    idx: np.ndarray
    x: np.ndarray
    names: tuple
    models: dict
    far: np.ndarray
    y: dict


def batches(r, inventory, controls=False, only_far=False):
    profile = pair_map(r.pos, r.simulated)
    pred = tr.binary(r.simulated)
    obs = tr.binary(r.measured)
    if controls:
        outside = tr.exterior(r.measured)
        matched = tr.bins(r.measured)
    for idx in tr.indices(len(r.pos)):
        far = np.min(np.diff(r.pos[idx], axis=0), axis=0) >= 50
        if only_far:
            idx = idx[:, far]
            far = far[far]
        if not len(far):
            continue
        calls = tr.cells(obs, idx)
        t = tr.target(calls)
        use = t.keep()
        for band, mask in zip(BANDS, (far, ~far), strict=True):
            c = inventory[band]
            c["triples"] += int(mask.sum())
            c["joint20"] += int((mask & (t.called >= 20)).sum())
            c["usable"] += int((mask & use).sum())
            c["even"] += int(t.even[mask & use].sum())
            c["odd"] += int(t.odd[mask & use].sum())
        if not use.any():
            continue
        idx = idx[:, use]
        far = far[use]
        y = {"all": tr.target(calls[use])}
        if controls:
            y.update(
                outside=tr.target(tr.cells(outside, idx)),
                matched=tr.target(tr.cells(obs, idx, matched)),
            )
        cells = tr.cells(pred, idx)
        law = tr.conditional(cells)
        for band, mask in zip(BANDS, (far, ~far), strict=True):
            inventory[band]["forced_predicted"] += int(
                (mask & (law.upper == law.lower)).sum()
            )
            inventory[band]["forced_measured"] += int(
                (
                    mask
                    & (np.min(calls[use][:, tr.ODD], axis=1) == 0)
                    & (np.min(calls[use][:, tr.EVEN], axis=1) == 0)
                ).sum()
            )
        values, names, spec = columns(profile, idx, cells, law)
        yield Batch(idx, values, names, spec, far, y)


class Accumulator:
    """Weighted moments plus an optional i.i.d. weighted sample with replacement."""

    def __init__(self, p, seed=None):
        self.x = np.zeros(p)
        self.xx = np.zeros((p, p))
        self.y = 0.0
        self.xy = np.zeros(p)
        self.weight = 0.0
        self.rng = None if seed is None else np.random.default_rng(seed)
        self.rows = np.empty((DRAW, p + 1)) if seed is not None else None

    def add(self, x, y, w):
        mass = w.sum()
        if mass <= 0:
            return
        self.x += w @ x
        self.y += w @ y
        self.xy += (w * y) @ x
        self.xx += (x.T * w) @ x
        self.weight += mass
        if self.rng is not None:
            take = self.rng.random(DRAW) < mass / self.weight
            loc = self.rng.choice(len(w), size=take.sum(), replace=True, p=w / mass)
            self.rows[take, :-1] = x[loc]
            self.rows[take, -1] = y[loc]

    def stats(self):
        w = self.weight
        check(w > 0, "No eligible training triples")
        return Moments(self.x / w, self.xx / w, float(self.y / w), self.xy / w)


@dataclass
class Calibration:
    terms: tuple
    spec: dict
    inventory: list
    ridge: dict
    trees: dict
    training: dict


def fit(regions, nonlinear=False, verbose=False):
    spec = None
    names = None
    records = []
    estimates = {}
    sample = {}
    for v, r in enumerate(regions):
        props = {b: Counter() for b in BANDS}
        stats = {}
        for t in batches(r, props):
            if names is None:
                names, spec = t.names, t.models
            check(t.names == names, "Feature names changed")
            if not r.window.startswith("W"):
                continue
            for band, mask in zip(BANDS, (t.far, ~t.far), strict=True):
                if not mask.any():
                    continue
                if band not in stats:
                    seed = (
                        SEED + int(r.window[1:])
                        if nonlinear and band == "far"
                        else None
                    )
                    stats[band] = Accumulator(t.x.shape[1], seed)
                stats[band].add(t.x[mask], t.y["all"].y[mask], t.y["all"].sets[mask])
        check(
            sum(s["triples"] for s in props.values()) == comb(len(r.pos), 3),
            "Triple coverage mismatch",
        )
        for band, c in props.items():
            records.append(
                dict(
                    window=r.window,
                    chrom=r.chrom,
                    band=band,
                    sites=len(r.pos),
                    draws=len(r.simulated),
                    measured=len(r.measured),
                    **{
                        k: c[k]
                        for k in (
                            "triples",
                            "joint20",
                            "usable",
                            "even",
                            "odd",
                            "forced_predicted",
                            "forced_measured",
                        )
                    },
                )
            )
        for band, m in stats.items():
            estimates[(r.window, band)] = m.stats()
            if m.rows is not None:
                sample[r.window] = m.rows
        if verbose and (v + 1) % 10 == 0:
            print("Counted", v + 1, "windows.", flush=True)
    ridge = {}
    trees = {}
    training = {}
    for chrom in CHROMS:
        for band in BANDS:
            other = [
                r.window
                for r in regions
                if r.chrom != chrom and (r.window, band) in estimates
            ]
            check(
                other and all(k.startswith("W") for k in other), "Wrong training side"
            )
            training[chrom, band] = tuple(other)
            terms = [estimates[k, band] for k in other]
            ridge[chrom, band] = {
                key: coefficients(terms, cols) for key, cols in spec.items()
            }
            if nonlinear and band == "far":
                from sklearn.ensemble import HistGradientBoostingRegressor

                training_rows = np.round(np.concatenate([sample[k] for k in other]), 10)
                for name in ("pairs", "score"):
                    model = HistGradientBoostingRegressor(
                        max_depth=4,
                        max_iter=100,
                        learning_rate=0.07,
                        early_stopping=False,
                        random_state=SEED,
                    )
                    trees[chrom, name] = model.fit(
                        training_rows[:, spec[name]], training_rows[:, -1]
                    )
    return Calibration(names, spec, records, ridge, trees, training)


def forecast(fitted, chrom, t, band, mask, nonlinear=False):
    x = t.x[mask]
    if nonlinear:
        return {
            name: np.clip(
                fitted.trees[chrom, name].predict(
                    np.ascontiguousarray(np.round(x[:, fitted.spec[name]], 10))
                ),
                0.0,
                1.0,
            )
            for name in ("pairs", "score")
        }
    out = {"coin": np.full(len(x), 0.5), "raw": x[:, -1]}
    for name, b in fitted.ridge[chrom, band].items():
        out[name] = np.clip(b[0] + x @ b[1:], 0.0, 1.0)
    return out
