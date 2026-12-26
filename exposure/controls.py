"""Same-library controls on the shared 14-position segment."""

from collections import defaultdict
from dataclasses import dataclass
from statistics import mean
from itertools import product
import argparse
import csv

import numpy as np
from activation.extract import require
from activation.tables import table
from . import model, panel, panel_reads, recount
from .run import keyed, OUT
from .source import ROOT

POWERS = panel_reads.POWERS
RULES = tuple(panel_reads.RULES)
MEASURES = ("down", "core", "adjacent", "distinct", "residual", "active", "tf")
HIGH = (5, 6, 7, 8)
TARGETS = ("with7", "without7")


@dataclass
class Block:
    values: dict
    match: dict
    sites: np.ndarray


def decode(r):
    n = int(r["short_complete"])
    code, cnt = (
        np.array([int(x) for x in r[k].split("|") if x], dtype=np.int64)
        for k in ("codes", "counts")
    )
    require(
        len(code) == len(cnt)
        and np.all((0 <= code) & (code < (1 << 14)))
        and np.all(np.diff(code) > 0)
        and np.all(cnt > 0)
        and cnt.sum() == n,
        "Short-read counts",
    )
    return code, cnt


def blocks(code, counts):
    """Group by the proximal three, then all seven non-D sites, in binary order."""
    bits = (code[:, None] & POWERS) != 0
    mark = bits[:, :7].mean(axis=1)
    n = counts.sum()
    require(n > 0, "Empty design")
    parts = {}
    for width in (3, 7):
        k = (code & 127) >> (7 - width)
        pop = np.bincount(k, weights=counts, minlength=1 << width)
        pos = np.bincount(k, weights=counts * mark, minlength=1 << width)
        parts[width] = (
            pop / n,
            np.divide(pos, pop, where=pop > 0, out=np.zeros_like(pos)),
        )
    return (counts @ bits) / n, float(mark.mean()), parts


def describe(row, published):
    code, cnt = decode(row)
    assigned, total, n, calls, marks = (
        int(row[k])
        for k in ("assigned", "converted", "short_complete", "down_calls", "down_marks")
    )
    valid = 7 * total
    require(
        assigned >= total >= n >= int(row["all_complete"])
        and valid >= calls >= n * 7
        and 0 <= marks <= calls,
        "Coverage",
    )
    site, distinct, match = blocks(code, cnt)
    low = marks / valid
    high = low + (valid - calls) / valid
    d = float(site[:7].mean())
    rem = marks - round(d * 7 * n)
    require(0 <= rem <= calls - 7 * n, "Called D totals")
    vals = dict(
        rows=n,
        assigned=assigned,
        converted=total,
        distinct_rows=len(code),
        down=d,
        lo=low,
        hi=high,
        core=float(site[7:10].mean()),
        adjacent=float(site[10:].mean()),
        distinct=distinct,
        residual=int(row["residual_short"]) / int(row["neutral_short"]),
        active=int(published["active"]) / int(published["rows"]),
        tf=int(published["bound"]) / int(published["rows"]),
    )
    return Block(vals, match, site)


def standardize(records):
    """Overlap of four empirical distributions. No model for unsupported states."""
    masses, means = map(np.array, zip(*records, strict=True))
    w = masses.min(axis=0)
    common = float(w.sum())
    require(
        np.allclose(masses.sum(axis=1), 1) and np.all(masses >= 0) and len(masses) == 4,
        "Pattern masses",
    )
    if not common:
        return 0.0, None
    # First two groups belong to a motif-bearing design. The next two are zero-site.
    d = np.array([1.0, -1.0, -1.0, 1.0]) @ means
    return common, float(d @ (w / common))


def contrast(high_a, high_b, zero_a, zero_b):
    """First minus second sample, then subtract the same contrast on the zero-site design."""
    four = high_a, high_b, zero_a, zero_b
    a, b, c, d = (t.values for t in four)
    min_n = min(x.values["rows"] for x in four)
    delta = dict(
        min_rows=min_n,
        supported=int(min_n >= 100),
        high=a["down"] - b["down"],
        zero=c["down"] - d["down"],
        lower=a["lo"] - b["hi"] - c["hi"] + d["lo"],
        upper=a["hi"] - b["lo"] - c["lo"] + d["hi"],
    )
    for k in MEASURES:
        delta[k] = a[k] - b[k] - c[k] + d[k]
    for w in (3, 7):
        overlap, effect = standardize([r.match[w] for r in four])
        delta["mass" + str(w)] = overlap
        delta["same" + str(w)] = effect
    positions = high_a.sites - high_b.sites - zero_a.sites + zero_b.sites
    require(abs(positions[:7].mean() - delta["down"]) < 1e-12, "D sites")
    return delta, positions


def source_rows():
    with (ROOT / "published.csv").open(encoding="ascii", newline="") as f:
        return keyed(list(csv.DictReader(f)), ("run", "rep", "background", "sites"))


def prepare():
    data = panel_reads.stored()
    observed = keyed(data, ("run", "method", "background", "sites"))
    pools = panel.libraries()
    require(len(data) == len(pools) * len(RULES) * len(panel.DESIGNS), "Layout")
    published = source_rows()
    earlier = keyed(recount.stored("quality"), ("run", "method"))
    out, pool, profiles = [], [], {}
    for lib, m in product(pools, RULES):
        run = lib["run"]
        tag = lib["group"].removesuffix("_extra")
        rep = int(lib["rep"])
        assigned = unexpected = short = filtered = 0
        allowed = panel.expected(lib["group"])
        for bg, n in panel.DESIGNS:
            row = observed[run, m, str(bg), str(n)]
            assigned += int(row["assigned"])
            if (bg, n) not in allowed:
                unexpected += int(row["assigned"])
                decode(row)
                continue
            if (bg, n) == panel.TARGET:
                q = earlier[run, m]
                require(
                    all(
                        row[a] == q[b]
                        for a, b in (
                            ("assigned", "assigned"),
                            ("converted", "converted"),
                            ("all_complete", "complete"),
                            ("down_calls", "called_down"),
                        )
                    )
                    and sum(map(int, q["marks"].split("|")[:7]))
                    == int(row["down_marks"]),
                    "Mapping differs from original reporter",
                )
            ref = published[run, str(rep), str(bg), str(n)]
            b = describe(row, ref)
            short += b.values["rows"]
            filtered += b.values["converted"]
            key = tag, rep, m, bg, n
            require(key not in profiles, "Duplicate panel group")
            profiles[key] = b
            out.append(
                dict(
                    group=tag,
                    rep=rep,
                    method=m,
                    run=run,
                    background=bg,
                    sites=n,
                    **b.values,
                )
            )
        require(
            assigned <= int(lib["pairs"])
            and 0 < short <= filtered <= assigned - unexpected,
            "Pool totals",
        )
        pool.append(
            dict(
                group=lib["group"],
                rep=rep,
                method=m,
                run=run,
                pairs=int(lib["pairs"]),
                assigned=assigned,
                off_panel=unexpected,
                converted_expected=filtered,
                short_expected=short,
            )
        )
    require(len(out) == 22 * len(RULES) * len(panel.DESIGNS), "Missing profile")
    return profiles, out, pool


def summarize(rows):
    out = dict(
        min_rows=min(x["min_rows"] for x in rows),
        supported=int(all(x["supported"] for x in rows)),
    )
    for k in ("high", "zero", "lower", "upper", *MEASURES):
        out[k] = mean(x[k] for x in rows)
    for w in ("3", "7"):
        out["min_mass" + w] = min(x["mass" + w] for x in rows)
        out["same" + w] = (
            mean(x["same" + w] for x in rows) if out["min_mass" + w] >= 0.5 else None
        )
    return out


def grouped(profiles):
    designs, groups, sites = [], [], []
    for c, rep, m, bg in product(model.ORDER, (1, 2), RULES, range(3)):
        left, right = model.CONTRASTS[c]
        rows, locations = {}, {}
        for n in range(1, 9 + int(bg > 0)):
            sel = [profiles[g, rep, m, bg, k] for k in (n, 0) for g in (left, right)]
            delta, s = contrast(*sel)
            rows[n], locations[n] = delta, s
            designs.append(
                dict(contrast=c, rep=rep, method=m, background=bg, sites=n, **delta)
            )
        for subset in TARGETS:
            use = [n for n in HIGH if subset == "with7" or n != 7]
            key = dict(contrast=c, rep=rep, method=m, background=bg, subset=subset)
            groups.append(dict(**key, **summarize([rows[n] for n in use])))
            if m == "gapped" and subset == "with7":
                for j, v in enumerate(np.mean([locations[n] for n in use], axis=0)):
                    sites.append(
                        dict(
                            contrast=c,
                            rep=rep,
                            background=bg,
                            position=int(panel_reads.SHORT_GRID[j]),
                            difference=float(v),
                        )
                    )
    return designs, groups, sites


def decision(groups):
    out = []
    for c, subset in product(model.ORDER, TARGETS):
        both = [r for r in groups if (r["contrast"], r["subset"]) == (c, subset)]
        main = [r for r in both if r["method"] == "gapped"]
        require(
            len(both) == 12 and len(main) == 6,
            "Expected three backgrounds, two replicates, two rules",
        )
        rep = [mean(r["down"] for r in main if r["rep"] == j) for j in (1, 2)]
        result = dict(contrast=c, subset=subset, rep1=rep[0], rep2=rep[1])
        for k in (
            "high",
            "zero",
            "down",
            "distinct",
            "core",
            "adjacent",
            "residual",
            "active",
            "tf",
            "lower",
            "upper",
        ):
            result[k] = mean(r[k] for r in main)
        for w in ("3", "7"):
            result["min_mass" + w] = min(r["min_mass" + w] for r in main)
            result["same" + w] = (
                mean(r["same" + w] for r in main)
                if result["min_mass" + w] >= 0.5
                else None
            )
        sign = 1 if result["down"] > 0 else -1
        consistent = all(r["supported"] and sign * r["down"] > 0 for r in both) and all(
            sign * a > 0.02 for a in rep
        )
        bounds = all((r["lower"] > 0 if sign == 1 else r["upper"] < 0) for r in main)
        out.append(
            dict(
                **result,
                min_rows=min(r["min_rows"] for r in both),
                positive=sum(r["down"] > 0 for r in main),
                passes=int(consistent),
                sign_bounded=int(bounds),
            )
        )
    return out


def comparators():
    """Repeat on identical source definitions across untreated series."""
    grouped = defaultdict(list)
    for row in source_rows().values():
        if int(row["sites"]) in HIGH:
            grouped[row["group"].removesuffix("_extra"), int(row["rep"])].append(row)
    out = []
    for (group, rep), rows in sorted(grouped.items()):
        require(len(rows) == 12, "Expected 5 to 8 sites on three backgrounds")
        out.append(
            dict(
                group=group,
                rep=rep,
                tf=mean(int(x["bound"]) / int(x["rows"]) for x in rows),
                active=mean(int(x["active"]) / int(x["rows"]) for x in rows),
            )
        )
    return out


def analysis():
    profiles, source, pool = prepare()
    designs, groups, sites = grouped(profiles)
    return dict(
        pools=pool,
        profiles=source,
        designs=designs,
        controls=groups,
        positions=sites,
        panel=decision(groups),
        comparators=comparators(),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    tables = analysis()
    for name, rows in tables.items():
        table(name, rows, args.write, directory=OUT)
    print("Change in downstream marking, in percentage points")
    print("Comparison  5-8 sites  0 sites   excess   rep 1    rep 2   panel rule")
    for x in tables["panel"]:
        if x["subset"] == "with7":
            print(
                f"{x['contrast']:<11} {x['high'] * 100:7.2f}  {x['zero'] * 100:7.2f}  {x['down'] * 100:7.2f}  {x['rep1'] * 100:7.2f} {x['rep2'] * 100:7.2f}    {'pass' if x['passes'] else 'hold'}"
            )


if __name__ == "__main__":
    main()
