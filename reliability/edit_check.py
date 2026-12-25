"""For each selected SMFNet comparison, withhold a whole column or individual calls."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from archived import LINKS, decode
from logic import APART, TOGETHER, Label
from project import OUT, Grid, panel, pinned


def profile(a, b, fav):
    """Return an optimal pair of counts per cost to minimize fav/(fav+other).

    a and b are classes under the original and toggled binary calls.
    Positive class fav is the numerator. The only useful moves are
    fav -> other, fav -> absent, absent -> other. Use replacements first.
    """
    if fav not in (APART, TOGETHER):
        raise ValueError("Invalid class")
    other = 3 - fav
    f = int((a == fav).sum())
    g = int((a == other).sum())
    if not f + g:
        raise ValueError("No double-long group")
    switch = int(((a == fav) & (b == other)).sum())
    drop = int(((a == fav) & (b == 0)).sum())
    add = int(((a == 0) & (b == other)).sum())
    result = [(f - k, g + k) for k in range(switch + 1)]
    f -= switch
    g += switch
    for r in range(1, drop + add + 1):
        # At fixed r, the derivative with respect to the number dropped
        # has constant sign, so either endpoint suffices.
        k = max(0, r - add) if f - g - r >= 0 else min(drop, r)
        x, y = f - k, g + r - k
        if not x + y:
            result.append(result[-1])
        else:
            result.append((x, y))
    return np.asarray(result, np.int64)


def minimum(high0, high1, low0, low1):
    h = profile(high0, high1, TOGETHER)
    lwr = profile(low0, low1, APART)
    # Use integer products. Direction is lost if the two remaining fractions
    # can tie or reverse, with a positive group size on each side.
    failure = h[:, 0, None] * lwr[None, :, 0] <= h[:, 1, None] * lwr[None, :, 1]
    i, j = np.nonzero(failure)
    if not len(i):
        return None, None, None
    k = int(np.argmin(i + j))
    return int(i[k] + j[k]), int(i[k]), int(j[k])


def possible(x, p, i, j, k, base):
    """Exactly two options per row, sometimes with the same classification."""
    from links import conditional_bounds

    unknown = x.copy()
    unknown[:, k] = -1
    q = Grid(unknown, p).at(i, j)
    choices = (~q.both_must, q.split_can, q.same_can)
    if (sum(m.astype(int) for m in choices) > 2).any():
        raise AssertionError("One missing bit cannot create three choices")
    toggle = base.copy()
    for tag, allowed in enumerate(choices):
        if ((base == tag) & ~allowed).any():
            raise AssertionError("Missing original outcome")
        toggle[(base != tag) & allowed] = tag
    exact = conditional_bounds(q)
    for positive, name in ((TOGETHER, "low"), (APART, "high")):
        a, b = profile(base, toggle, positive)[-1]
        value = a / (a + b) if positive == TOGETHER else b / (a + b)
        if value != exact[name]:
            raise AssertionError("Cost calculation missed exact limit")
    return exact, toggle


def labels(x, p, i, j):
    return Label.prepare(x, p).classes([i], [j])[:, 0]


def freq(c):
    return float((c == TOGETHER).sum() / (c > 0).sum()) if (c > 0).any() else None


def scan_one(row):
    x0, x1 = [decode(row[k], len(panel.unpack(row["positions"]))) for k in ("original", "edited")]
    p = np.asarray(panel.unpack(row["positions"]))
    i, j = np.searchsorted(p, [int(row["left"]), int(row["right"])])
    if i >= j or p[i] != int(row["left"]) or p[j] != int(row["right"]):
        raise ValueError("Unknown endpoints")
    observed = [labels(x, p, i, j) for x in (x0, x1)]
    for prefix, y in zip(("x", "y"), observed):
        if (y > 0).sum() != int(row["n" + prefix]) or (y == TOGETHER).sum() != int(row[prefix]):
            raise AssertionError("Changed observed model counts")
    delta = freq(observed[1]) - freq(observed[0])
    if abs(delta - float(row["delta"])) > 1e-10 or not delta:
        raise AssertionError("Changed fraction")
    meta = {k: row[k] for k in ("window", "version", "changes", "left", "right")}
    details = []
    for k, pos in enumerate(p):
        if k == i or k == j:
            continue
        cases = []
        for x, a in zip((x0, x1), observed):
            limits, b = possible(x, p, i, j, k, a)
            cases.append((a, b, limits))
        high, low = (cases[1], cases[0]) if delta > 0 else (cases[0], cases[1])
        min_n, hi_n, lo_n = minimum(*high[:2], *low[:2])
        dlow = cases[1][2]["low"] - cases[0][2]["high"]
        dhigh = cases[1][2]["high"] - cases[0][2]["low"]
        conditional = dlow > 0 if delta > 0 else dhigh < 0
        if conditional != (min_n is None) or not dlow - 1e-12 <= delta <= dhigh + 1e-12:
            raise AssertionError("Sharp interval and loss count disagree")
        may_empty = any(z[2]["both_min"] == 0 for z in cases)

        keep = np.arange(len(p)) != k
        new_i = i - int(k < i)
        new_j = j - int(k < j)
        if len(p[keep]) < 3:
            raise AssertionError("Insufficient positions for short-grid caller")
        together = np.concatenate([x0[:, keep], x1[:, keep]], axis=0)
        on_reduced = labels(together, p[keep], new_i, new_j)
        scores = [freq(a) for a in np.split(on_reduced, 2)]
        changed = scores[1] - scores[0] if None not in scores else None
        status = (
            "empty"
            if changed is None
            else "tie"
            if changed == 0
            else "same"
            if delta * changed > 0
            else "opposite"
        )
        details.append(
            meta
            | dict(
                site=int(pos),
                where="inside" if i < k < j else "flank",
                low=dlow,
                high=dhigh,
                conditional=conditional,
                may_empty=may_empty,
                certified=conditional and not may_empty,
                minimum=min_n,
                missing_wt=lo_n if delta > 0 else hi_n,
                missing_edited=hi_n if delta > 0 else lo_n,
                shortened=changed,
                outcome=status,
            )
        )
    critical = min(
        (r for r in details if r["minimum"] is not None),
        key=lambda r: (r["minimum"], r["site"]),
        default=None,
    )
    simple = meta | {key: row[key] for key in ("x", "nx", "y", "ny", "delta", "holm_p")}
    summary = simple | dict(
        positions=len(details),
        inside=j - i - 1,
        fail=sum(not r["certified"] for r in details),
        inside_fail=sum(not r["certified"] and r["where"] == "inside" for r in details),
        outside_fail=sum(not r["certified"] and r["where"] == "flank" for r in details),
        may_empty=sum(r["may_empty"] for r in details),
        site=critical["site"] if critical else None,
        minimum=critical["minimum"] if critical else None,
        worst_low=min(r["low"] for r in details),
        worst_high=max(r["high"] for r in details),
        **{
            "removed_" + name: sum(r["outcome"] == name for r in details)
            for name in ("same", "tie", "opposite", "empty")
        },
    )
    return summary, details


def scan(inputs=LINKS, out=OUT):
    pinned()
    records = panel.read(inputs)
    lines = []
    links = []
    for record in records:
        info, details = scan_one(record)
        lines.append(info)
        links.extend(details)
    if len(lines) != 32:
        raise AssertionError("Candidate count changed")
    panel.save(out / "edit_links.csv", lines)
    panel.save(out / "edit_sites.csv.gz", links)
    print("Verified", len(lines), "frozen comparisons and", len(links), "single-site challenges.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, default=LINKS)
    cli.add_argument("--out", type=Path, default=OUT)
    scan(**vars(cli.parse_args()))
