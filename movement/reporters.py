"""Compare rank compatibility and changes in the odds ratio on the same probes."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from collections import Counter

from footprint_atlas import coupling, thresholds
from patches.tables import data, emit, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
SOURCE = ROOT.parent / "swaps" / "results"
FAMILY = 162


def direction(a):
    return int(a > 0) - int(a < 0)


def common(v):
    z = set(map(direction, v))
    return z.pop() if len(z) == 1 else 0


def format_value(x):
    return f"{float(x):.10f}"


def run():
    panel = coupling.table(SOURCE / "eight_hours.csv")
    odds = {
        (
            f"B{r['background']}-{int(r['slot']) - 1}to{r['slot']}",
            int(r["left"]),
            int(r["right"]),
        ): int(r["gapped"])
        for r in data(SOURCE / "edges.csv")
    }
    require(
        len(panel.rows) == len(odds) == FAMILY and len(panel.samples) == 4,
        "Panel changed",
    )
    details, edges = [], []
    for (edit, i, j), samples in sorted(panel.rows.items()):
        info = dict(
            edit=edit, left=i, right=j, local=int(i == 274 + 37 * (int(edit[-1]) - 1))
        )
        primary, complete = [], []
        ps = []
        require(set(samples) == set(panel.samples), "Missing sample")
        for sample, (a, b) in sorted(samples.items()):
            z = thresholds.bounds(a, b)
            paired = thresholds.bounds(a[:4], b[:4]).forced
            p = thresholds.tails(a, b)
            threshold = thresholds.break_rate(a, b)
            primary.append(z.forced)
            complete.append(paired)
            ps.append(p)
            details.append(
                dict(
                    **info,
                    sample=sample,
                    wt=sum(a),
                    alt=sum(b),
                    wt_read=sum(a[:4]),
                    alt_read=sum(b[:4]),
                    lower=format_value(z.lower),
                    upper=format_value(z.upper),
                    exception=format_value(z.forced),
                    readable=format_value(paired),
                    status=z.status,
                    break_rate=str(threshold),
                    together=coupling.decimal(p[0]),
                    split=coupling.decimal(p[1]),
                )
            )
        tails = list(map(max, zip(*ps, strict=True)))
        bound = min(F(1), 2 * FAMILY * min(tails))
        edges.append(
            dict(
                **info,
                readable=sum(bool(v) for v in complete),
                forced=sum(bool(v) for v in primary),
                readable_common=common(complete),
                common=common(primary),
                p_adjusted=coupling.decimal(bound),
                passes=int(20 * bound <= 1),
                odds_change=odds.pop((edit, i, j)),
            )
        )
    require(not odds and len(details) == FAMILY * 4, "Different comparison set")
    return details, edges


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    details, edges = run()
    emit("reporters.csv.gz", details, write, OUT)
    emit("links.csv", edges, write, OUT)
    for locality in (1, 0):
        rows = [r for r in details if r["local"] == locality]

        print(
            "Same block" if locality else "Other blocks",
            len(rows),
            Counter(r["status"] for r in rows),
        )
    print(
        "Common direction, passed, odds change",
        *[sum(bool(z[k]) for z in edges) for k in ("common", "passes", "odds_change")],
    )


def summary():
    rows = data(OUT / "reporters.csv.gz")
    links = data(OUT / "links.csv")
    print("Measured human reporters at 8 hours. One DNA block changes at each step.")
    print(
        "An exception means no one-way movement at each site can explain all four counts."
    )
    print("We do not track individual molecules between sequences.\n")
    print("Positions          Rows   Readable only   Forced   Unresolved   Compatible")
    for g, label in (("1", "Changed block"), ("0", "Other blocks")):
        values = [r for r in rows if r["local"] == g]
        counts = Counter(v["status"] for v in values)
        print(
            f"{label:16} {len(values):6} {sum(bool(float(v['readable'])) for v in values):14} {counts['split'] + counts['together']:8} {counts['unresolved']:12} {counts['compatible']:12}"
        )
    print("Readable only counts exceptions after dropping incomplete records.")
    print("Forced counts exceptions after allowing every value of the missing calls.")
    print(
        f"Same direction across all four samples   {sum(v['common'] != '0' for v in links)}/{len(links)} links."
    )
    print(
        "A compatible pair can still change its odds ratio and its within-group rate."
    )


if __name__ == "__main__":
    main()
