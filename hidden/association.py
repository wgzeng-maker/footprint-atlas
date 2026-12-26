"""Can a change in agreement be explained by changing site frequencies alone?"""

from math import comb, prod
import numpy as np

if __package__:
    from .limits import signed_lower
    from .pairs import agreement_delta, cell_counts, support
else:
    from limits import signed_lower
    from pairs import agreement_delta, cell_counts, support

TESTS = 790 * 4
METHODS = ("reference", "direct", "shared", "half")


def tables(x, ij):
    """Ordered 00,01,10,11 counts for all unordered pairs."""
    a, b = ij
    m = x.sum(0, dtype=np.int64)
    z = x.astype(float)
    ab = np.rint((z.T @ z)[ij]).astype(np.int64)
    return np.stack((len(x) - m[a] - m[b] + ab, m[b] - ab, m[a] - ab, ab), axis=-1)


def odds_agreement(wt, alt):
    """Same WT odds or fitted common odds. Use smoothed tables of equal depth."""
    wt, alt = np.asarray(wt, dtype=float), np.asarray(alt, dtype=float)
    if wt.shape != alt.shape or wt.shape[-1] != 4 or min(wt.min(), alt.min()) < 0:
        raise ValueError("Expected two nonnegative tables")
    if not np.array_equal(wt.sum(-1), alt.sum(-1)):
        raise ValueError("Match training depths")
    wt = (wt + 0.5) / (wt.sum(-1, keepdims=True) + 2.0)
    alt = (alt + 0.5) / (alt.sum(-1, keepdims=True) + 2.0)

    def bounds(p):
        x, y = p[..., 2] + p[..., 3], p[..., 1] + p[..., 3]
        return x, y, np.maximum(0, x + y - 1.0), np.minimum(x, y)

    def odds(x, y, z):
        return (1 - x - y + z) * z, (x - z) * (y - z)

    x, y, lx, ux = bounds(alt)
    a, b, la, ua = bounds(wt)
    total = wt[..., 3] + alt[..., 3]
    wa, wb = odds(a, b, wt[..., 3])

    def solve(shared):
        # With a common fit, the two 11 cells must sum to the pooled total.
        lo, hi = (
            (np.maximum(lx, total - ua), np.minimum(ux, total - la))
            if shared
            else (lx, ux)
        )
        for _ in range(52):
            value = (lo + hi) * 0.5
            num, den = odds(x, y, value)
            left, right = odds(a, b, total - value) if shared else (wa, wb)
            greater = num * right > den * left
            hi = np.where(greater, value, hi)
            lo = np.where(greater, lo, value)
        return 1.0 - x - y + lo + hi

    reference = solve(False)
    direct = alt[..., 0] + alt[..., 3]
    return dict(
        reference=reference,
        direct=direct,
        shared=solve(True),
        half=(reference + direct) * 0.5,
    )


def common_odds_test(wt, alt):
    """Two-sided, doubled smaller tail conditional on margins and pooled counts."""
    wt, alt = tuple(map(int, wt)), tuple(map(int, alt))
    if len(wt) != 4 or len(alt) != 4 or min(*wt, *alt) < 0:
        raise ValueError("Bad table")
    total = tuple(x + y for x, y in zip(wt, alt, strict=True))
    x, y, n = alt[2] + alt[3], alt[1] + alt[3], sum(alt)
    start = max(0, x + y - n, x - total[2], y - total[1])
    stop = min(x, y, total[3], total[0] - n + x + y)
    below = above = mass = 0
    for j in range(start, stop + 1):
        config = (n - x - y + j, y - j, x - j, j)
        weight = prod(comb(v, k) for v, k in zip(total, config, strict=True))
        mass += weight
        if j <= alt[3]:
            below += weight
        if j >= alt[3]:
            above += weight
    return min(1.0, 2 * min(above, below) / mass)


def fair_tail(gain, loss):
    """Paired sign test in a direction determined before these draws."""
    n = gain + loss
    return sum(comb(n, i) for i in range(gain, n + 1)) / (1 << n)


def fixed(x, y, i, j, sign, extra):
    ref = cell_counts(x, i, j)
    alt = cell_counts(y, i, j)
    expected = odds_agreement(ref, alt)
    original = (ref[0] + ref[3] + 1) / (len(x) + 2)
    shift = expected["direct"] - original
    raw = agreement_delta(x, y, i, j)
    delta = y[:, [i, j]].astype(int) - x[:, [i, j]]
    row = dict(
        n=len(x),
        raw=raw.mean(),
        first=delta[:, 0].mean(),
        second=delta[:, 1].mean(),
        smoothed=shift,
        from_sites=expected["reference"] - original,
        residual=expected["direct"] - expected["reference"],
        **{
            f"{ver}_{k}": int(v)
            for ver, z in (("wt", ref), ("alt", alt))
            for k, v in zip(("00", "01", "10", "11"), z, strict=True)
        },
    )
    if extra:
        d = raw * sign
        gains = int((d > 0).sum())
        losses = int((d < 0).sum())
        p = fair_tail(gains, losses)
        h = len(x) // 2
        crossed = [
            common_odds_test(cell_counts(u, i, j), cell_counts(v, i, j))
            for u, v in ((x[:h], y[h:]), (x[h:], y[:h]))
        ]
        row.update(
            gains=gains,
            losses=losses,
            sign_p=p,
            sign_adj=min(1.0, TESTS * p),
            shift_lower=signed_lower(d, 0.05 / TESTS),
            odds_1=crossed[0],
            odds_2=crossed[1],
            odds_adj=min(1.0, TESTS * max(crossed)),
        )
    return row


def association(key, p, x, y, obs, gate, tail, output):
    i, j = np.searchsorted(p, [gate["at"], gate["other"]])
    sign = 1 if gate["first"] + gate["second"] >= 0 else -1
    common = dict(
        edit=key,
        left=int(p[i]),
        right=int(p[j]),
        selected=int(gate["pair_10"]),
        reproduced=int(gate.get("best_extra_10", 0)),
        direction=sign,
        **support(obs, i, j),
    )
    output["diagnosis"].append(
        dict(**common, part="check", **fixed(x[64:], y[64:], i, j, sign, False))
    )
    if tail is None:
        return
    u, v = tail
    output["diagnosis"].append(
        dict(**common, part="extra", **fixed(u, v, i, j, sign, True))
    )
    ij = np.triu_indices(len(p), 1)
    forecast = odds_agreement(tables(x, ij), tables(y, ij))
    actual = tables(v, ij)
    target = (actual[:, 0] + actual[:, 3]) / len(v)
    masks = {
        "all": np.ones(len(target), dtype=bool),
        "separated": p[ij[1]] - p[ij[0]] >= 50,
    }
    if gate["pair_10"]:
        masks["selected"] = (ij[0] == i) & (ij[1] == j)
    for group, mask in masks.items():
        if not np.any(mask):
            continue
        errors = {
            method: np.mean((forecast[method][mask] - target[mask]) ** 2)
            for method in METHODS
        }
        output["forecasts"].append(
            dict(
                edit=key,
                window=key[:3],
                group=group,
                pairs=int(mask.sum()),
                extra=len(v),
                **errors,
                direct_gain=errors["reference"] - errors["direct"],
                shared_gain=errors["shared"] - errors["direct"],
            )
        )


def overview(rows):
    for group in ("all", "separated", "selected"):
        for panel in ("both", "single"):
            data = [
                r
                for r in rows
                if r["group"] == group and (panel == "both" or "+" not in r["edit"])
            ]
            keys = sorted({r["window"] for r in data})
            regions = []

            def summarize(window, items):
                loss = {k: np.mean([r[k] for r in items]) for k in METHODS}
                return dict(
                    group=group,
                    panel=panel,
                    window=window,
                    edits=len(items) if window != "pooled" else len(data),
                    windows=1 if window != "pooled" else len(keys),
                    **loss,
                    direct_gain=loss["reference"] - loss["direct"],
                    shared_gain=loss["shared"] - loss["direct"],
                )

            for key in keys:
                row = summarize(key, [r for r in data if r["window"] == key])
                regions.append(row)
                yield row
            if len(keys) >= 2:
                pooled = summarize("pooled", regions)
                for metric in ("direct_gain", "shared_gain"):
                    vals = np.array([r[metric] for r in regions])
                    leave = (vals.sum() - vals) / (len(vals) - 1)
                    pooled[metric + "_wins"] = int((vals > 0).sum())
                    pooled[metric + "_min"] = leave.min()
                    pooled[metric + "_max"] = leave.max()
                yield pooled
