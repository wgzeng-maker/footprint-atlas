"""Retrospective checks for the two ways of counting joined runs. CPU only."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import numpy as np

from archived import TAIL, decode
from branches import analyze, saved
from project import Rules, panel, pinned, published

LINES = (1, 5, 10, 15, 20)


def direct(p, x, y, threshold=70):
    """All complete-grid counts from direct run membership, without the missing-value solver."""
    if x.shape != y.shape or not len(x) or not np.isin((x, y), [0, 1]).all():
        raise ValueError("Use equal, complete samples for this archive check")
    i, j = np.triu_indices(len(p), 1)
    n = len(x)

    def count(data):
        label = published(data, p, Rules(cutoff=threshold)) == 3
        same, either = [], []
        # Within a continuous long run the count of accessible marks is constant.
        zeros = np.cumsum(data == 0, axis=1, dtype=np.int32)
        for start in range(0, len(i), 512):
            lft, rgt = i[start : start + 512], j[start : start + 512]
            yes = label[:, lft] & label[:, rgt]
            same.append((yes & (zeros[:, lft] == zeros[:, rgt])).sum(0))
            either.append(yes.sum(0))
        return np.concatenate(same), np.concatenate(either)

    a, b = count(x)
    c, d = count(y)
    inc = c - a
    cn = c * b - a * d
    tot = b * d
    reverse = (cn * inc < 0) & (tot > 0)
    overall = inc / n
    within = np.divide(cn, tot, out=np.full(len(i), np.nan), where=tot > 0)
    margin = np.where(reverse, np.minimum(abs(overall), abs(within)), 0)
    return dict(
        left=p[i],
        right=p[j],
        x=a,
        nx=b,
        y=c,
        ny=d,
        overall=overall,
        within=within,
        margin=margin,
        inc=inc,
        cn=cn,
        tot=tot,
        reverse=reverse,
        n=n,
    )


def at_least(tab, k):
    return (
        tab["reverse"]
        & (abs(tab["inc"]) * 100 >= k * tab["n"])
        & (abs(tab["cn"]) * 100 >= k * tab["tot"])
    )


def pick(tab, minimum=1):
    ok = tab["reverse"] & (tab["nx"] >= minimum) & (tab["ny"] >= minimum)
    if not ok.any():
        return None
    return int(np.argmax(np.where(ok, tab["margin"], -1)))


def case(meta, first, k, second, mode, cutoff=70):
    row = meta | dict(mode=mode, cutoff=cutoff, selection_n=first["n"], evaluation_n=second["n"])
    for key in (
        "left",
        "right",
        "selected_overall",
        "selected_within",
        "selected_ten",
        "x",
        "nx",
        "y",
        "ny",
        "overall",
        "within",
        "repeats",
        "repeats_ten",
    ):
        row[key] = None
    if k is None:
        return row
    row.update(
        left=first["left"][k],
        right=first["right"][k],
        selected_overall=first["overall"][k],
        selected_within=first["within"][k],
        selected_ten=at_least(first, 10)[k],
    )
    for key in ("x", "nx", "y", "ny", "overall"):
        row[key] = second[key][k]
    if second["tot"][k]:
        repeats = second["reverse"][k] and second["inc"][k] * first["inc"][k] > 0
        row.update(
            within=second["within"][k],
            repeats=repeats,
            repeats_ten=repeats and at_least(second, 10)[k],
        )
    return row


def cross_check(item, tab):
    n = 0
    categories = Counter()
    for k, z in enumerate(analyze(item)):
        if (z["left"], z["right"]) != (tab["left"][k], tab["right"][k]):
            raise AssertionError("Coordinate mismatch")
        for field, label in (
            ("wt_same", "x"),
            ("wt_both", "nx"),
            ("alt_same", "y"),
            ("alt_both", "ny"),
        ):
            if not z[field + "_min"] == z[field + "_max"] == tab[label][k]:
                raise AssertionError("Direct counts and scanner differ")
        if (z["result"] == "opposite") != tab["reverse"][k]:
            raise AssertionError("Disagreement on direction")
        categories[z["result"]] += 1
        n += 1
    if n != len(tab["left"]):
        raise AssertionError("Skipped comparison")
    return categories


def study(verify=False):
    pinned()
    extra = {(r["window"], r["version"]): r for r in panel.read(TAIL)}
    summary, checks, counts = [], [], Counter()
    for item in saved():
        meta = {k: item.info[k] for k in ("window", "version")}
        p, x, y = item.grid
        main = direct(p, x, y)
        if verify:
            counts.update(cross_check(item, main))
        top = pick(main)
        info = meta | dict(pairs=len(main["x"]), opposing=main["reverse"].sum())
        info.update({"at_" + str(k): at_least(main, k).sum() for k in LINES})
        info.update(
            top_left=main["left"][top] if top is not None else None,
            top_right=main["right"][top] if top is not None else None,
            score=main["margin"][top] if top is not None else None,
        )
        summary.append(info)
        train = direct(p, x[:64], y[:64])
        test = direct(p, x[64:], y[64:])
        for threshold in (1, 12):
            checks.append(
                case(meta, train, pick(train, threshold), test, "half_min" + str(threshold))
            )
        r = extra.pop((meta["window"], meta["version"]), None)
        if r:
            n = int(r["n"])
            if panel.unpack(r["positions"]) != p.tolist():
                raise AssertionError("Additional positions differ")
            u, v = [decode(r[key], len(p), n) for key in ("original", "edited")]
            for cutoff in (60, 70, 80):
                checks.append(case(meta, main, top, direct(p, u, v, cutoff), "additional", cutoff))
    if extra:
        raise AssertionError("Unmatched additional comparisons")
    if verify:
        print("All pair counts matched the scanner.", dict(counts))
    return summary, checks


def report(summary, checks):
    print("SAVED PREDICTIONS    /    Opposite changes with two denominators\n")
    print("Minimum shift in both     Pair rows      Edits     Windows")
    for t in (0, *LINES):
        key = "at_" + str(t) if t else "opposing"
        subset = [r for r in summary if r[key]]
        cases = sum(r[key] for r in subset)
        title = "Any nonzero" if t == 0 else "1 point" if t == 1 else f"{t} points"
        print(
            f"{title:<22} {cases:>12,} {len(subset):>10} {len({r['window'] for r in subset}):>11}"
        )
    print(f"All pairs = {sum(r['pairs'] for r in summary):,}. These share draws and loci.")
    for mode in ("half_min1", "half_min12"):
        rows = [r for r in checks if r["mode"] == mode]
        selected = [r for r in rows if r["left"] is not None]
        test = [r for r in selected if r["within"] is not None]
        big = [r for r in test if r["selected_ten"]]
        print(f"\nRequired first-half group size per allele = {mode.split('min')[1]}")
        print(f"  Selected {len(selected)}/{len(rows)}. Defined on second half {len(test)}.")
        print(f"  Both signs repeated {sum(r['repeats'] for r in test)}/{len(test)}.")
        print(
            f"  Of {len(big)} evaluable selections reaching 10 points, {sum(r['repeats_ten'] for r in big)} repeated at 10 points."
        )
    for cutoff in (60, 70, 80):
        print(f"\nAdditional draws    long threshold {cutoff} bases    same selected coordinates")
        print("Window  Edit       Pair          N   Joined / both long     All     Within")
        for r in checks:
            if r["mode"] != "additional" or r["cutoff"] != cutoff:
                continue
            pair = f"{r['left']}--{r['right']}"
            fractions = f"{r['x']}/{r['nx']} -> {r['y']}/{r['ny']}"
            cond = "--" if r["within"] is None else f"{100 * r['within']:+.1f}"
            print(
                f"{r['window']:<8}{r['version']:<10} {pair:<10} {r['evaluation_n']:4}   {fractions:<20} {100 * r['overall']:+6.1f}   {cond:>6}"
            )
    print("\nChanges in percentage points. All additional draws come from one locus.")
    print("These are follow-up checks on selected simulations. No edited DNA was measured.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify-scan", action="store_true", help="Compare all counts to branches.py")
    cli.add_argument("--out", type=Path, help="Write detailed checks in a new CSV")
    args = cli.parse_args()
    summary, checks = study(args.verify_scan)
    report(summary, checks)
    if args.out:
        table = {(s["window"], s["version"]): s for s in summary}
        with args.out.open("x", encoding="utf8", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            for i, r in enumerate(checks):
                row = table[r["window"], r["version"]] | r
                if not i:
                    out.writerow(row.keys())
                out.writerow(map(panel.number, row.values()))


if __name__ == "__main__":
    main()
