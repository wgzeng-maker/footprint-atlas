"""Find a basis numerically, then recover and certify an exact rational optimum."""

from fractions import Fraction as F
from math import lcm

import numpy as np
from scipy.optimize import linprog

from patches.tables import require


def recover(mat, rhs):
    """Solve a full-column-rank integer linear system with rational right side.

    Use small integer row operations on the supported variables only.
    Feasibility in the full original system is checked separately.
    """
    scale = lcm(*(x.denominator for x in rhs))
    rows = mat.tolist()
    for row, b in zip(rows, rhs, strict=True):
        row.append(b.numerator * (scale // b.denominator))
    n = mat.shape[1]
    for i in range(n):
        candidates = (j for j in range(i, len(rows)) if rows[j][i])
        pivot = min(candidates, key=lambda j: abs(rows[j][i]), default=None)
        require(pivot is not None, "Dependent support")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        p = rows[i]
        for j in range(i + 1, len(rows)):
            r = rows[j]
            if r[i]:
                a, b = p[i], r[i]
                for k in range(i, n + 1):
                    r[k] = a * r[k] - b * p[k]
    out = [F(0)] * n
    for i in reversed(range(n)):
        r = rows[i]
        out[i] = (
            F(r[-1], scale) - sum(r[j] * out[j] for j in range(i + 1, n) if r[j])
        ) / r[i]
    return out


def solve(lp):
    """For minima, dual weights of <= rows must be nonpositive."""
    e = lp.equalities
    m, n = len(lp.rows), len(lp.cost)
    a = np.zeros((m, n), dtype=int)
    for i, row in enumerate(lp.rows):
        for j, v in row:
            a[i, j] = v
    b = np.asarray(lp.rhs, dtype=float)
    res = linprog(
        lp.cost,
        A_ub=a[e:],
        b_ub=b[e:],
        A_eq=a[:e],
        b_eq=b[:e],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-10,
            "dual_feasibility_tolerance": 1e-10,
        },
    )
    require(res.success, "Optimization failed")
    support = np.flatnonzero(res.x > 1e-11)
    # Equalities plus tight inequality rows suffice at a vertex.
    active = np.r_[np.arange(e), e + np.flatnonzero(res.slack < 1e-11)]
    vals = recover(a[active][:, support], [lp.rhs[i] for i in active])
    primal = [F(0)] * n
    for j, v in zip(support, vals, strict=True):
        primal[j] = v
    dual = [
        F(float(v)).limit_denominator(100000)
        for v in np.r_[res.eqlin.marginals, res.ineqlin.marginals]
    ]
    lp.check(primal, dual)
    return primal, dual
