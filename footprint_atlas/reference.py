"""What original DNA molecules alone can tell us about a prediction."""

import csv
import gzip
import hashlib
import io
from pathlib import Path

import numpy as np

from .core import LABELS, check
from .cooccurrence import payload
from .design import grid
from .compatibility import SINGLE, can_enter, histogram, gap, limits, projected_counts
from .observability import compatible, opportunities, span
from . import store, pairs

HASH = "c99d924cded9ff644fe0b1bf0ac8f5be400bfe061e2e68d434324637422b4a02"


def archive(windows):
    raw = gzip.decompress(Path(__file__).with_name("mouse.csv.gz").read_bytes())
    check(hashlib.sha256(raw).hexdigest() == HASH, "Original mouse calls changed")
    calls = {}
    for row in csv.DictReader(io.StringIO(raw.decode("ascii"))):
        k = row["window"]
        check(k in windows and k not in calls, "Unknown or repeated original region")
        p = windows[k][0]
        check("|".join(map(str, p)) == row["sites"], "Original sites are misaligned")
        vals = np.frombuffer(bytes.fromhex(row["calls"]), dtype=np.uint8)
        check((vals <= 2).all(), "Invalid original call")
        calls[k] = vals.astype(np.int8).reshape(int(row["rows"]), len(p)) - 1
    check(calls.keys() == windows.keys(), "Incomplete original panel")
    return calls


def bracketed(w, cfg):
    """Use only recorded call presence on both exterior sides of the map."""
    p = w.positions["WT"]
    m = w.measured["WT"] >= 0
    return m[:, p < w.center - cfg.radius].any(1) & m[
        :, p >= w.center + cfg.radius
    ].any(1)


def selection(w, cfg, x, left, right):
    split = bracketed(w, cfg)
    z = left | right
    result = {}
    bins = []
    rates = []
    for name, take in (("bracketed", split), ("other", ~split)):
        sample = x[take]
        freq = histogram(compatible(sample, left, right, cfg.threshold)[1])
        bins.append(freq)
        result[name] = dict(
            rows=len(sample),
            resolved=sum(freq[i] for i in SINGLE),
            complete=int((sample[:, z] >= 0).all(1).sum()),
            frequency=freq,
        )
        sub = sample[:, z]
        n = (sub >= 0).sum(0)
        rates.append(((sub == 1).sum(0) / np.maximum(1, n), n >= 10))
    if min(map(sum, bins)) >= 20:
        common = rates[0][1] & rates[1][1]
        result.update(
            difference=limits(*bins),
            positions=int(common.sum()),
            mean_absolute=float(abs(rates[0][0] - rates[1][0])[common].mean())
            if common.any()
            else None,
        )
    return result


def labels(w, cfg):
    """Apply the same flank rule to the original before looking at any alternative outcomes."""
    entries = [grid(w, tag, cfg, groups=True) for tag in sorted(w.edits)]
    ref = next((g for g in entries if not g.blocked), None)
    if ref is None:
        return dict(status="grid_changed")
    coords = ref.retained
    ix = ref.wt[ref.mask]
    left = (coords >= w.center - cfg.radius) & (coords < w.center)
    right = (coords >= w.center) & (coords < w.center + cfg.radius)
    zone = left | right
    if min(left.sum(), right.sum()) < cfg.min_sites:
        return dict(status="few_flank_sites")
    measured = w.measured["WT"][:, ix]
    if not len(measured):
        return dict(status="no_rows")

    def tally(rows):
        return histogram(compatible(rows, left, right, cfg.threshold)[1])

    actual = tally(measured)
    result = dict(
        status="complete" if (~zone).sum() >= cfg.min_sites else "flanks_only",
        selection=selection(w, cfg, measured, left, right),
        observed=actual,
        resolved=sum(actual[i] for i in SINGLE),
        groups=[
            dict(state=label, definite=actual[m], possible=can_enter(actual, m))
            for m, label in zip(SINGLE, LABELS, strict=True)
        ],
    )
    model = w.predictions.get("WT")
    if model is not None:
        for key, start, stop in (("pilot", 0, 64), ("later", 64, 192)):
            if len(model) < stop:
                continue
            selected = model[start:stop, ix]
            if (selected[:, zone] < 0).any():
                continue
            freq = tally(selected)
            result[key] = freq
            result[key + "_gap"] = gap(freq, actual)
    if "pilot" in result and "later" in result:
        result["between"] = gap(result["pilot"], result["later"])
    return result


def ref_record(w, cfg):
    p = w.positions["WT"]
    x = w.measured["WT"]
    stats = np.column_stack([p, (x == 1).sum(0), (x >= 0).sum(0)]).tolist()
    return dict(
        window=w.name,
        rows=len(x),
        sites=stats,
        assignment=labels(w, cfg),
        coverage=[
            opportunities(p, x, w.start, w.stop, width) for width in (15, 30, 50, 147)
        ],
        targets=[
            dict(label=name, **span(p, x, a, b))
            for name, (a, b) in sorted(w.regions.items())
        ],
    )


def report(base, blocks, cfg):
    """Keep original measured rows separate. One support table per window, no mutation score."""
    estimates = {}
    for w in blocks:
        if not w.archive_original and cfg.mode != "both":
            continue
        if not len(w.measured.get("WT", ())):
            continue
        estimates[w.name] = ref_record(w, cfg)
    if not estimates:
        return {}
    (base / "original").mkdir()
    rows = []
    for j, w in enumerate((b for b in blocks if b.name in estimates), 1):
        record = estimates[w.name]
        original = w.measured["WT"]
        pos = w.positions["WT"]
        info = record["assignment"]
        record["counts"] = f"original/{j:05d}.csv.gz"
        rows.append(
            dict(
                window=w.name,
                rows=len(original),
                sites=len(pos),
                status=info["status"],
                resolved=info.get("resolved"),
                ambiguous=len(original) - info["resolved"]
                if "resolved" in info
                else None,
                later_gap=info.get("later_gap", {}).get("distance"),
                witness=info.get("later_gap", {}).get("witness"),
                counts=record["counts"],
                bracketed=info.get("selection", {}).get("bracketed", {}).get("rows"),
                bracketed_resolved=info.get("selection", {})
                .get("bracketed", {})
                .get("resolved"),
            )
        )
        ij = np.triu_indices(len(pos), 1)
        counts = pairs.counts(original, ij)
        table = np.column_stack([pos[ij[0]], pos[ij[1]], counts])
        with store.text_output(base / record["counts"]) as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["left", "right", "n00", "n01", "n10", "n11"])
            for i in range(0, len(table), 4096):
                writer.writerows(table[i : i + 4096].tolist())
    store.save_rows(base / "original.csv", rows)
    return estimates


def attach(record, w, cfg):
    """Include joint reference counts only at the few highlighted pairs."""
    if record["source"] != "predicted":
        return
    for k in ("all", "bracketed"):
        out = stress(w, record["version"], cfg, spanning=k == "bracketed")
        if out:
            record.setdefault("stress", {})[k] = out
    pos, x = w.positions["WT"], w.measured["WT"]
    for ex in record["pairs"]["examples"]:
        cols = np.searchsorted(pos, [ex["left"], ex["right"]])
        q = x[:, cols].copy()
        q[q < 0] = 2
        hist = np.bincount(3 * q[:, 0] + q[:, 1], minlength=9)
        ordered = hist[[0, 1, 3, 4, 2, 5, 6, 7, 8]].tolist()
        ex["original_observed"] = ordered[:4]
        ex["paired_original"] = payload(ordered)


def stress(w, tag, cfg, *, spanning=False, supplemental=None):
    """Descriptive sensitivity assuming transfer of original measurement patterns."""
    if not len(w.measured.get("WT", ())) or not w.predictions:
        return None
    g = grid(w, tag, cfg, groups=True)
    if g.blocked or g.changed:
        return None
    p = g.retained
    left = (p >= w.center - cfg.radius) & (p < w.center)
    right = (p >= w.center) & (p < w.center + cfg.radius)
    if min(left.sum(), right.sum(), (~(left | right)).sum()) < cfg.min_sites:
        return None
    if supplemental is None:
        a, b = g.rows(w, tag, slice(64, 192))
        if min(len(a), len(b)) < 128:
            return None
    else:
        a, b = supplemental
        check(
            a.shape == b.shape and a.shape[1] == len(w.positions["WT"]),
            "Unmatched supplemental draws",
        )
        a, b = a[:, g.wt[g.mask]], b[:, g.alt[g.mask]]
    if (a[:, left | right] < 0).any() or (b[:, left | right] < 0).any():
        return None
    obs = w.measured["WT"][:, g.wt[g.mask]]
    if spanning:
        obs = obs[bracketed(w, cfg)]
        if len(obs) < 20:
            return None
    later = [histogram(compatible(z, left, right, cfg.threshold)[1]) for z in (b, a)]
    masked = [projected_counts(z, obs, left, right, cfg.threshold) for z in (b, a)]
    full = limits(*later)
    bound = limits(*masked)
    check(
        full["low"] == full["high"] and bound["low"] <= full["low"] <= bound["high"],
        "The true labels must be an allowed completion",
    )
    return dict(
        masks=len(obs),
        draws=len(a),
        complete=full["low"],
        **bound,
        wt=masked[1],
        alt=masked[0],
    )
