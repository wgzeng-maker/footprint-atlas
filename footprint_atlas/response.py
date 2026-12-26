"""Empirical worst-error limits for a fixed response to molecular patterns."""

import csv
from math import isfinite
import numpy as np


def validate(frequencies, means):
    p, y = np.asarray(frequencies, float), np.asarray(means, float)
    if (
        p.ndim != 2
        or min(p.shape) < 1
        or p.shape[0] < 2
        or y.shape != (p.shape[0],)
        or not np.isfinite(y).all()
        or not np.isfinite(p).all()
        or p.min() < 0
        or np.max(abs(p.sum(1) - 1.0)) > 1e-10
        or y.min() < 0
        or y.max() > 1
    ):
        raise ValueError(
            "Expect probability distributions and one mean in [0,1] per sample"
        )
    return p, y


def witness(frequencies, means, contrast):
    """Lower bound using just sample weights. Negative values are uninformative."""
    p, y = validate(frequencies, means)
    c = np.asarray(contrast, float)
    if c.shape != y.shape or not np.isfinite(c).all() or np.abs(c).sum() > 1 + 1e-10:
        raise ValueError("Need one weight per sample, absolute sum at most one")
    target = float(c @ y)
    possible = float(np.maximum(c @ p, 0).sum())
    return dict(
        response_contrast=target,
        largest_pattern_contrast=possible,
        signed_lower=target - possible,
    )


def solve(frequencies, means):
    """Minimize maximum absolute error. Return *one* optimal dual contrast."""
    try:
        from scipy.optimize import linprog
    except ImportError as e:
        raise ImportError(
            "The response command needs SciPy. Install the response extra."
        ) from e
    p, y = validate(frequencies, means)
    p = p[:, p.max(0) > 0]
    n, bins = p.shape
    # f in [0,1]^bins and a slack e. Both signs of residual are bounded by e.
    a = np.column_stack([np.vstack([p, -p]), -np.ones(2 * n)])
    result = linprog(
        np.r_[np.zeros(bins), 1.0],
        A_ub=a,
        b_ub=np.r_[y, -y],
        bounds=[(0, 1)] * bins + [(0, None)],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not result.success:
        raise ValueError("Unable to verify the fixed-response bound")
    gap = float(result.x[-1])
    dual = result.ineqlin.marginals
    c = dual[:n] - dual[n:]
    if gap < 1e-10:
        c = np.zeros(n)
    c = c / max(1.0, abs(c).sum())
    lower = witness(p, y, c)["signed_lower"]
    error = float(abs(y - p @ result.x[:-1]).max())
    if max(abs(error - gap), abs(lower - gap)) > 2e-7:
        raise ValueError("Numerical bounds did not agree")
    return gap, c


def read(stream):
    try:
        r = csv.reader(stream, strict=True)
        header = next(r, [])
        if (
            len(header) < 3
            or header[:2] != ["sample", "mean"]
            or len(set(header)) != len(header)
            or any(not x or not x.isprintable() or x.strip() != x for x in header)
        ):
            raise ValueError("Use sample,mean followed by distinct pattern names")
        rows = {}
        for line, record in enumerate(r, 2):
            if len(record) != len(header):
                raise ValueError(f"Wrong number of columns in row {line}")
            name, mean, *cells = record
            if (
                not name
                or not name.isprintable()
                or name.strip() != name
                or name in rows
            ):
                raise ValueError(f"Missing, repeated or invalid sample in row {line}")
            if not all(x.isascii() and x.isdecimal() for x in cells):
                raise ValueError(f"Need nonnegative integer counts in row {line}")
            counts = list(map(int, cells))
            total = sum(counts)
            try:
                value = float(mean)
            except ValueError as e:
                raise ValueError(f"Invalid mean in row {line}") from e
            if not total or not isfinite(value) or not 0 <= value <= 1:
                raise ValueError(
                    f"Need a nonempty sample and mean in [0,1] in row {line}"
                )
            rows[name] = ([x / total for x in counts], value)
    except csv.Error as e:
        raise ValueError("Malformed response CSV") from e
    if len(rows) < 2:
        raise ValueError("Need at least two samples")
    return header[2:], rows


def from_tables(first, held=None):
    """Pattern order in the held input is immaterial. Sample names align the contrast."""
    patterns, rows = read(first)
    p, y = zip(*rows.values())
    gap, c = solve(p, y)
    out = dict(
        patterns=len(patterns),
        samples=len(rows),
        minimum_error=gap,
        sample_weights={k: float(v) for k, v in zip(rows, c, strict=True)},
        training=witness(p, y, c),
    )
    if held is not None:
        columns, other = read(held)
        if set(columns) != set(patterns) or set(rows) != set(other):
            raise ValueError("Use the same sample and pattern names in both tables")
        q, z = zip(*(other[k] for k in rows))
        out["held"] = witness(q, z, c)
    return out


def show(result):
    print("Smallest possible worst error for a fixed pattern response")
    print(f"  First table   {result['minimum_error'] * 100:.3f} percentage points")
    if "held" in result:
        lower = result["held"]["signed_lower"]
        print(
            f"  Second table  at least {max(0.0, lower) * 100:.3f} points using frozen weights"
        )
        if lower <= 1e-8:
            print("  The frozen comparison gives no positive lower bound here.")
    print(
        "Empirical fractions only. Sampling and annotation errors can also cause a gap."
    )
