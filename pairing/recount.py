"""Independently reconstruct the two primary fits using bitsets and least squares.

Only input loading is shared. The fit stacks rows and solves penalized least
squares directly. The main program instead combines window moments and
solves the standardized normal equations.
"""

import csv
from pathlib import Path
import numpy as np
from footprint_atlas import data
from footprint_atlas.core import check

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "pairing" / "results"


def read(path):
    with path.open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def cell_counts(records, i, j):
    bits = []
    for row in records.T:
        a, b = [int.from_bytes(np.packbits(row == k).tobytes(), "big") for k in (0, 1)]
        bits.append((a, b))
    return np.array(
        [
            [
                (bits[u][k] & bits[v][t]).bit_count()
                for k, t in ((0, 0), (0, 1), (1, 0), (1, 1))
            ]
            for u, v in zip(i, j, strict=True)
        ],
        dtype=np.int64,
    )


def markov(x):
    """Propagate 2-by-2 probability tables along the ordered sites."""
    n = x.shape[1]
    links = cell_counts(x, np.arange(n - 1), np.arange(1, n)) + 0.5
    links = links.reshape(-1, 2, 2)
    moves = links / links.sum(2, keepdims=True)
    result = np.zeros((n, n))
    for j in range(1, n):
        joint = links[j - 1].copy()
        for i in range(j - 1, -1, -1):
            a, b, c, d = joint.ravel()
            result[i, j] = a * d / (a * d + b * c)
            if i:
                # Reverse P(first|second), preserving the earlier marginal.
                prev = links[i - 1]
                joint = (prev / prev.sum(axis=0)) @ joint
    check(np.allclose(moves.sum(2), 1), "Transitions")
    return result


def global_control(x, i, j):
    total = x.sum(axis=1, dtype=float)
    parts = []
    for k in range(0, len(i), 1024):
        a = x[:, i[k : k + 1024]].astype(float)
        b = x[:, j[k : k + 1024]].astype(float)
        rest = total[:, None] - a - b

        def unit(y):
            v = y - y.mean(0)
            den = np.linalg.norm(v, axis=0)
            return v / np.where(den > 1e-9, den, 1.0)

        t = unit(rest)
        parts.extend((unit(a) * t).sum(0) * (unit(b) * t).sum(0))
    return np.array(parts)


def design(p, q, i, j):
    x = np.asarray(p, dtype=float)
    dist = x[j] - x[i]
    knots = [
        1,
        4,
        8,
        12,
        16,
        24,
        32,
        40,
        50,
        64,
        80,
        100,
        125,
        150,
        180,
        225,
        275,
        350,
        450,
        600,
        800,
    ]
    near = np.array([q[abs(x - y) <= 32].mean() for y in x])
    basic = []
    for z in (q, near, q - near):
        basic.extend([(z[i] + z[j]) / 2, abs(z[i] - z[j]), z[i] * z[j]])
    flag = (np.arange(len(x))[None, :] >= i[:, None]) & (
        np.arange(len(x))[None, :] <= j[:, None]
    )
    cnt = flag.sum(axis=1)
    avg = (flag @ q) / cnt
    spread = np.sqrt(np.maximum(0, (flag @ (q * q)) / cnt - avg**2))
    basic.extend(
        [
            avg,
            spread,
            np.log(cnt),
            cnt / (dist + 1),
            abs(avg - basic[0]),
            np.repeat(q.mean(), len(i)),
            np.repeat(q.std(), len(i)),
            np.repeat(len(q) / 1024, len(i)),
        ]
    )
    return [np.maximum(0, np.log((1 + dist) / (h + 1))) for h in knots], basic


def window(w, expected):
    pos = w.positions["WT"]
    x = w.predictions["WT"]
    if w.name in ("R00", "R01"):
        x = x[48:]
    i, j = np.triu_indices(len(pos), 1)
    sel = pos[j] - pos[i] >= 50
    i, j = i[sel], j[sel]
    cells = cell_counts(w.measured["WT"], i, j)
    a, b, c, d = cells.T
    enough = cells.sum(1) >= 20
    pos_yes = a * d
    n = pos_yes + b * c
    ok = enough & (n > 0)
    for label, v in (
        ("pairs", len(i)),
        ("covered", enough.sum()),
        ("informative", ok.sum()),
        ("comparisons", n[ok].sum()),
    ):
        check(int(expected[label]) == v, label)
    i, j = i[ok], j[ok]
    weight = n[ok] / n[ok].sum()
    y = pos_yes[ok] / n[ok]
    check(abs(weight @ y - float(expected["rate"])) < 1e-9, "Measured rate")
    a, b, c, d = (cell_counts(x, i, j) + 0.5).T
    direct = a * d / (a * d + b * c)
    p = (x.astype(float).sum(0) + 1) / (len(x) + 2)
    baseline, profile = design(pos, p, i, j)
    chain = markov(x)[i, j]
    proj = global_control(x, i, j)
    factors = [np.ones(len(i))] + [
        np.exp((pos[i].astype(float) - pos[j]) / r) for r in (80, 300)
    ]
    cols = baseline + [
        k * v
        for block in (profile, [chain, proj], [direct])
        for k in factors
        for v in block
    ]
    return np.column_stack(cols), weight, y, direct


def run():
    expected = {
        r["window"]: r for r in read(FOLDER / "windows.csv") if r["view"] == "primary"
    }
    which = {
        r["window"]: r["region"].split(":")[0]
        for r in read(ROOT / "support/provenance/recount.csv")
    }
    blocks = {w.name: window(w, expected[w.name]) for w in data.files("archive")}
    check(len(blocks) == 110, "Input panel")
    counts = np.arange(81)
    models = {
        "distance": counts[:21],
        "profile": counts[:72],
        "controls": counts[:78],
        "paired": np.r_[0:72, 78:81],
        "combined": counts,
    }
    for test in ("chr8", "chr16"):
        keys = [k for k in blocks if which[k] != test and k.startswith("W")]
        x, w, y = [np.concatenate([blocks[k][idx] for k in keys]) for idx in range(3)]
        w = w / len(keys)
        mu = w @ x
        target = w @ y
        x -= mu
        sd = np.sqrt(w @ (x * x))
        useful = sd > 1e-6
        x[:, useful] /= sd[useful]
        x *= np.sqrt(w[:, None])
        for method, cols in models.items():
            take = cols[useful[cols]]
            predictors = np.vstack((x[:, take], np.sqrt(0.001) * np.eye(len(take))))
            response = np.r_[(y - target) * np.sqrt(w), np.zeros(len(take))]
            beta = np.linalg.lstsq(predictors, response, rcond=None)[0]
            for name, (features, wt, truth, raw) in blocks.items():
                if which[name] != test:
                    continue
                pred = np.clip(
                    target + ((features[:, take] - mu[take]) / sd[take]) @ beta, 0, 1
                )
                for rule, pr in [(method, pred), ("raw", raw)]:
                    value = wt @ ((truth - pr) ** 2 + truth * (1 - truth))
                    check(
                        abs(value - float(expected[name][rule])) < 1e-7,
                        f"{name} {rule} independent loss",
                    )
    print(
        "Primary counts, chain propagation and squared losses independently verified in 110 windows."
    )


if __name__ == "__main__":
    run()
