"""Compare empirical two-rate error floors with direct linear programs on raw bins."""

from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack

from check_order import OUT, edge_histogram, read, need


def convert(hist, view):
    lo, hi, exact = Counter(), Counter(), Counter()
    for word, n in hist.items():

        def record(fill):
            bits = [i if i != 2 else fill for i in word]
            if view != "individual":
                bits = [a * b for a, b in zip(bits[::2], bits[1::2], strict=True)]
                if view == "count":
                    bits.sort()
            return sum(v << i for i, v in enumerate(bits))

        a, b = record(0), record(1)
        lo[a] += n
        hi[b] += n
        if a == b:
            exact[a] += n
    return lo, hi, exact


def order_matrix(words):
    """Only impose cover relations. Rows are sorted by increasing bit count."""
    w = np.array(words, dtype=np.int64)
    # Each row lists the strict successors of the corresponding word as a bit set.
    above = (w[:, None] & w[None, :]) == w[:, None]
    np.fill_diagonal(above, False)
    succ = [
        int.from_bytes(r, "little")
        for r in np.packbits(above, axis=1, bitorder="little")
    ]
    smaller = []
    larger = []
    for i, mask in enumerate(succ):
        while mask:
            j = (mask & -mask).bit_length() - 1
            need(j > i)
            smaller.append(i)
            larger.append(j)
            mask &= ~(succ[j] | 1 << j)
    n = len(smaller)
    return coo_matrix(
        (
            np.repeat([1.0, -1.0], n),
            (np.tile(np.arange(n), 2), np.array(smaller + larger, dtype=int)),
        ),
        shape=(n, len(w) + 1),
    )


def estimate(u, v, rows, strict, prefix):
    codes = sorted(u.keys() | v.keys(), key=lambda a: (a.bit_count(), a))
    data = np.array([[q[c] for c in codes] for q in (u, v)], dtype=float)
    data /= data.sum(axis=1, keepdims=True)
    constraints = np.column_stack([np.vstack([data, -data]), -np.ones(4)])
    if strict:
        constraints = vstack([constraints, order_matrix(codes)], format="csc")
    rhs = np.zeros(constraints.shape[0])
    obj = np.zeros(len(codes) + 1)
    obj[-1] = 1
    for r in rows:
        a, b = float(r["first"]), float(r["second"])
        rhs[:4] = a, b, -a, -b
        solution = linprog(
            obj,
            constraints,
            rhs,
            bounds=(0, 1),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if (
            not solution.success
            or abs(solution.fun - float(r[prefix + "error"])) > 5e-8
        ):
            raise ValueError(
                f"Calibration disagreement at {r['view']}, {r['target']}, {r['sites']}, {r['minute']}"
            )
        lam, cap = (float(r[prefix + k]) for k in ("weight", "support"))
        need(abs(max(0, lam * a - (1 - lam) * b - cap) - solution.fun) < 5e-8)
        need(np.max(constraints @ solution.x - rhs) < 5e-8)


def main():
    raw = edge_histogram()
    batches = defaultdict(list)
    for r in read(OUT / "calibration.csv"):
        key = (
            int(r["sites"]),
            int(r["minute"]),
            r["series"],
            int(r["rep"]),
            r["method"],
            r["view"],
            r["family"],
        )
        batches[key].append(r)
    total = 0
    for (n, t, s, rep, m, view, family), rows in batches.items():
        need(len(rows) == 3)
        a, b = [convert(raw[n, t, k, s, rep, m], view) for k in (1, 2)]
        monotone = family == "monotone"
        estimate(a[2], b[2], rows, monotone, "cc_")
        if monotone:
            estimate(a[1], b[0], rows, True, "")
        else:
            # Incomplete rows on either side get separate free coefficients.
            u, v = a[2].copy(), b[2].copy()
            u[1 << 17] = sum(a[0].values()) - sum(u.values())
            v[1 << 18] = sum(b[0].values()) - sum(v.values())
            estimate(u, v, rows, False, "")
        total += 2 * len(rows)
        if total % 576 == 0:
            print("Checked", total, "linear programs.", flush=True)
    need(total == 2304)
    print("All empirical error floors agree with linear programming.")


if __name__ == "__main__":
    main()
