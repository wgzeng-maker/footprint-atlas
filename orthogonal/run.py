"""Compare allele imbalance in public DNase alignments to held Fiber-seq calls.

Default offline replay needs only the bundled count tables. No coordinates or
sequences appear in these tables. See PLAN.md for the read selection.
"""

import argparse
import csv
import io
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
FIELD = HERE.parent / "field" / "results"
LIBS = json.loads((HERE / "libraries.json").read_text())
LABS = ("Duke", "UW")
SETTINGS = ("primary", "no_cut", "no_unique", "uncollapsed", "mapq20")
MIN_ENDS = 10
SEED = 75114
N_BOOT = 10000


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def dump(rows):
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue().encode()


def counts(calls, size, allowed, setting):
    """Group by 5-prime end and strand within one file and locus."""
    check(setting in SETTINGS, "Unknown selection")
    cut = unique = mq = 0
    groups = defaultdict(list)
    for index, (j, rc, alt, q) in enumerate(calls):
        check(
            0 <= j < size and rc in (0, 1) and alt in (0, 1) and 0 < q <= 255,
            "Bad fragment",
        )
        distance = size - 1 - j if rc else j
        if distance < 6 and setting != "no_cut":
            continue
        cut += 1
        if j not in allowed and setting != "no_unique":
            continue
        unique += 1
        if q < 20 and setting == "mapq20":
            continue
        mq += 1
        groups[index if setting == "uncollapsed" else (j, rc)].append(alt)
    ends = [0, 0]
    mixed = duplicates = conflicts = 0
    for v in groups.values():
        if len(set(v)) == 2:
            mixed += 1
            conflicts += len(v)
        else:
            duplicates += len(v) - 1
            ends[v[0]] += 1
    check(sum(ends) + duplicates + conflicts == mq, "Lost ends")
    return dict(
        exact=len(calls),
        buffer=cut,
        unique=unique,
        mapq=mq,
        conflicts=mixed,
        conflict_reads=conflicts,
        duplicates=duplicates,
        wt=ends[0],
        alt=ends[1],
    )


def inspect(fibers, cache):
    from source import identity, mapped
    from genome import verify

    sites = mapped(fibers, cache)
    masks = verify(cache, sites)["masks"]
    for lib in LIBS:
        code = lib["lab"] + str(lib["replicate"])
        size = 20 if lib["lab"] == "Duke" else 36
        obj = json.loads((cache / (code + ".json")).read_text())
        check(
            obj["identity"] == identity([lib, sites])
            and obj["rows"].keys() == sites.keys(),
            "Incomplete or changed extraction",
        )
        for region, site in sites.items():
            data = obj["rows"][region]
            passed = region in masks
            allowed = masks[region][str(size)] if passed else []
            check(
                len(set(allowed)) == len(allowed) and set(allowed) <= set(range(size)),
                "Invalid mask",
            )
            for method in SETTINGS:
                yield dict(
                    lab=lib["lab"],
                    file=code,
                    region=region,
                    setting=method,
                    lift=int(site is not None),
                    identical=int(passed),
                    starts=len(allowed),
                    raw=data.get("raw", 0),
                    **counts(data["matched"] if passed else [], size, allowed, method),
                )


def fibers():
    found = {
        r["region"]
        for r in read(FIELD / "local.csv")
        if r["passes"] == "True" and r["question"] == "site"
    }
    panel = {
        r["region"]: r["chromosome"]
        for r in read(FIELD / "regions.csv")
        if r["status"] == "scored"
    }
    out = {}
    for row in read(FIELD / "nominated.csv"):
        if row["question"] != "site":
            continue
        region = row["region"]
        data = [
            [tuple(map(int, row[d + "_" + v].split("|"))) for v in ("wt", "alt")]
            for d in ("forward", "reverse")
        ]
        check(
            all(sum(c) > 0 and c[2:] == (0, 0) for side in data for c in side),
            "Unscorable site",
        )
        delta = sum(b[1] / sum(b) - a[1] / sum(a) for a, b in data) / 2
        a, b = [
            [sum(x[1] for x in cells), sum(map(sum, cells))]
            for cells in zip(*data, strict=True)
        ]
        out[region] = dict(
            region=region,
            chromosome=panel[region],
            focal=int(region in found),
            offset=int(row["left"]),
            wt_protected=a[0],
            wt_reads=a[1],
            alt_protected=b[0],
            alt_reads=b[1],
            protection=round(delta, 12),
        )
    check(out.keys() == panel.keys() and len(found) == 3, "Unexpected Fiber panel")
    return out


def fmt(x):
    return "" if not np.isfinite(x) else f"{x:.9g}"


def weighted_corr(m):
    """Weighted Pearson correlation from [n, sum x, sum y, sum xx, sum yy, sum xy]."""
    n, x, y, xx, yy, xy = np.moveaxis(np.array(m, dtype=float), -1, 0)
    vx, vy = n * xx - x * x, n * yy - y * y
    # Suppress roundoff in a bootstrap sample with no predictor variation.
    ok = (n >= 3) & (vx > 1e-14 * n * n) & (vy > 1e-14 * n * n)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(ok, np.clip((n * xy - x * y) / np.sqrt(vx * vy), -1, 1), np.nan)


def correlation(data, chromosomes):
    """Resample the entire panel's chromosomes. Keep the lab-specific coverage filter."""
    matrix = np.zeros((len(chromosomes), 6))
    for r in data:
        x, y = r["protection"], r["alt_fraction"]
        matrix[chromosomes.index(r["chromosome"])] += np.array(
            [1, x, y, x * x, y * y, x * y]
        )
    full = matrix.sum(0)
    omitted = weighted_corr(full - matrix)
    k = len(chromosomes)
    sample = np.random.default_rng(SEED).multinomial(k, np.full(k, 1 / k), size=N_BOOT)
    values = weighted_corr(sample @ matrix)
    valid = values[np.isfinite(values)]
    defined = omitted[np.isfinite(omitted)]
    lo, hi = (
        np.quantile(valid, [0.025, 0.975])
        if len(valid) >= 0.95 * N_BOOT
        else (np.nan, np.nan)
    )
    return dict(
        regions=len(data),
        chromosomes=int((matrix[:, 0] > 0).sum()),
        r=fmt(weighted_corr(full)),
        lower=fmt(lo),
        upper=fmt(hi),
        boot_defined=len(valid),
        omit_min=fmt(min(defined, default=np.nan)),
        omit_max=fmt(max(defined, default=np.nan)),
        omit_defined=len(defined),
    )


FIELDS = (
    "raw exact buffer unique mapq conflicts conflict_reads duplicates wt alt".split()
)


def summarize(ledger):
    panel = fibers()
    chrom = sorted(set(x["chromosome"] for x in panel.values()))
    seen = set()
    pools = defaultdict(Counter)
    allowed = {
        lab: {lab + str(lib["replicate"]) for lib in LIBS if lib["lab"] == lab}
        for lab in LABS
    }
    for row in ledger:
        lab, s, region, f = row["lab"], row["setting"], row["region"], row["file"]
        key = (lab, s, region, f)
        check(
            key not in seen
            and lab in LABS
            and f in allowed[lab]
            and region in panel
            and s in SETTINGS,
            "Unexpected input",
        )
        seen.add(key)
        v = Counter({k: int(row[k]) for k in FIELDS})
        check(
            all(n >= 0 for n in v.values())
            and all(v[a] >= v[b] for a, b in zip(FIELDS[:4], FIELDS[1:5]))
            and v["conflict_reads"] >= 2 * v["conflicts"]
            and v["mapq"] == v["wt"] + v["alt"] + v["conflict_reads"] + v["duplicates"],
            "Invalid exclusion ledger",
        )
        pools[lab, s, region].update(v)
    check(len(seen) == len(LIBS) * len(panel) * len(SETTINGS), "Missing ledger row")
    totals = []
    comparisons = []
    focus = []
    for method in SETTINGS:
        for lab in LABS:
            group = []
            total = Counter()
            for region, b in panel.items():
                c = pools[lab, method, region]
                total.update(c)
                n = c["wt"] + c["alt"]
                y = c["alt"] / n if n else None
                agrees = "insufficient"
                if n >= MIN_ENDS:
                    product = b["protection"] * (y - 0.5)
                    agrees = (
                        "same" if product < 0 else "opposite" if product > 0 else "tie"
                    )
                item = dict(
                    **b,
                    setting=method,
                    lab=lab,
                    wt_ends=c["wt"],
                    alt_ends=c["alt"],
                    ends=n,
                    alt_fraction=y,
                    expected_direction=agrees,
                )
                if b["focal"]:
                    focus.append(item)
                if n >= MIN_ENDS:
                    group.append(item)
            n = total["wt"] + total["alt"]
            totals.append(
                dict(
                    setting=method,
                    lab=lab,
                    **{k: total[k] for k in FIELDS},
                    ends=n,
                    alt_fraction=fmt(total["alt"] / n) if n else "",
                    covered=len(group),
                    focal_covered=sum(d["focal"] for d in group),
                )
            )
            for scope in ("all", "omit_three"):
                d = [r for r in group if scope == "all" or not r["focal"]]
                comparisons.append(
                    dict(setting=method, lab=lab, scope=scope, **correlation(d, chrom))
                )
    return {"focal": focus, "counts": totals, "correlation": comparisons}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fibers", type=Path)
    ap.add_argument("--cache", type=Path)
    ap.add_argument(
        "--out",
        type=Path,
        help="New folder for rebuilding all results from private caches",
    )
    a = ap.parse_args()
    if bool(a.fibers) != bool(a.cache) or (a.out and not a.cache):
        ap.error("Rebuilding requires --fibers and --cache together")
    ledger = (
        list(inspect(a.fibers, a.cache))
        if a.cache
        else read(RESULTS / "exclusions.csv")
    )
    tables = {"exclusions": ledger, **summarize(ledger)}
    if a.out:
        a.out.mkdir(parents=True, exist_ok=False)
    for label, data in tables.items():
        path = (a.out or RESULTS) / (label + ".csv")
        if a.out:
            path.write_bytes(dump(data))
        else:
            check(path.read_bytes() == dump(data), "Mismatch in " + label)
    for label in ("counts", "focal", "correlation"):
        print(
            dump([r for r in tables[label] if r["setting"] == "primary"])
            .decode()
            .strip()
        )


if __name__ == "__main__":
    main()
