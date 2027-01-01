"""Score each frozen nomination on separate draws, grouped by region and cutoff."""

import argparse
from collections import defaultdict

from .study import OUT
from triage.flags import emit, data, require


def success(row, cutoff):
    q = min(int(row[s]) for s in ("wt1", "alt1", "wt2", "alt2"))
    return q > 0 and 200 * q >= cutoff * int(row["n"])


def evaluate(rows):
    for cutoff in (0, 5, 10, 15, 20):
        by = defaultdict(dict)
        for row in rows:
            key, edit = row["method"], row["edit"]
            require(edit not in by[key], "Duplicate winner")
            by[key][edit] = success(row, cutoff)
        ref = by["pairs"]
        require(
            len(ref) == 101 and ref == by["direct"], "Missing or inconsistent controls"
        )
        regions = sorted({k[:3] for k in ref})
        for method, group in by.items():
            require(group.keys() == ref.keys(), "Incomplete control")
            for reg in ("all", *regions):
                for skip in ("", *regions) if reg == "all" else ("",):
                    keys = {k for k in ref if reg in ("all", k[:3]) and k[:3] != skip}
                    p = {k for k in keys if ref[k]}
                    c = {k for k in keys if group[k]}
                    yield dict(
                        cutoff=cutoff,
                        method=method,
                        window=reg,
                        omit=skip,
                        edits=len(keys),
                        pairs=len(p),
                        comparison=len(c),
                        common=len(c & p),
                        pairs_only=len(p - c),
                        other_only=len(c - p),
                    )


def run(write=False):
    rows = data(OUT / "side_control.csv") + data(OUT / "side_odds.csv")
    counts = list(evaluate(rows))
    for r in counts:
        if r["window"] == "all" and not r["omit"] and r["cutoff"] == 10:
            print(
                f"{r['method']:<12} {r['comparison']:>2} edits of {r['edits']}. Overlap with pairs {r['common']}."
            )
    emit("side_scores.csv", counts, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
