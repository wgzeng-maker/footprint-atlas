"""Test power to distinguish two specified conditional distributions on public DNA."""

import argparse
import csv
import gzip
import hashlib
import io
from collections import Counter
from fractions import Fraction
from pathlib import Path
from activation.tables import table
from footprint_atlas.core import check
from visibility import records_io
from . import laws, ordering

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "visibility"
OUT = ROOT / "pairing" / "results"


def forecasts():
    checks = {
        row.split()[1]: row.split()[0]
        for row in (SITE / "contents.sha256").read_text().splitlines()
        if row.strip()
    }
    for stem in ("sites", "fragments", "pilot"):
        path = "inputs/" + stem + ".csv.gz"
        raw = gzip.decompress((SITE / path).read_bytes())
        check(hashlib.sha256(raw).hexdigest() == checks[path], "Changed source " + stem)
    pred = {}
    for r in csv.DictReader(io.StringIO(raw.decode("ascii"))):
        k = int(r["locus"]), r["version"]
        check(k not in pred, "Repeated forecast")
        pred[k] = r
    loci = records_io.load()
    check(len(loci) == 66, "Panel size")
    for d in loci:
        cols = [j for j, s in enumerate(d.sites) if s.core]
        check(
            len(cols) == 4 and all(d.sites[j].shared for j in cols),
            "Four shared targets",
        )
        vals = []
        for label in records_io.VERSIONS:
            r = pred.pop((d.k, label))
            check(
                [d.sites[j].pos for j in cols]
                == list(map(int, r["offsets"].split("|")))
                and d.tag0 == int(r["tag0"])
                and d.chrom == int(r["chr"]),
                "Wrong reference",
            )
            v = [r[f"p{q:04b}"] for q in range(16)]
            check(
                abs(sum(Fraction(x) for x in v) - 1) < Fraction(1, 10**9),
                "Probabilities",
            )
            vals.append(v)
        yield d, cols, vals
    check(not pred, "Unmatched probabilities")


def observe(d, cols, lib, strict=False):
    counts = [Counter(), Counter()]
    num = 0
    keep = 0
    for f in d.fragments:
        if f.lib != lib:
            continue
        num += 1
        if strict and not f.tight:
            continue
        keep += 1
        word = "".join(f.calls[j] for j in cols)
        if set(word) <= set("oP"):
            ix = int(word.translate(str.maketrans("oP", "01")), 2)
            counts[f.version][ix] += 1
    x, y = [tuple(d[j] for j in range(16)) for d in counts]
    check(num >= keep >= sum(x) + sum(y), "Incomplete histogram")
    if lib < 2 and not strict:
        check(min(sum(x), sum(y)) >= 3 and keep == sum(x) + sum(y), "Primary panel")
    return x, y, num, keep


def prepare(mode, selection):
    groups = {}
    records = []
    libs = (2, 3) if selection == "additional" else (0, 1)
    for d, cols, q in forecasts():
        for lib in libs:
            name = records_io.LIBS[lib]
            a, b, n, k = observe(d, cols, lib, selection == "strict")
            experiment = laws.distribution(a, b, *q, mode)
            groups[name, d.k] = experiment
            records.append(
                dict(
                    selection=selection,
                    condition=mode,
                    library=name,
                    locus=d.k,
                    raw=n,
                    accepted=k,
                    b6=sum(a),
                    cast=sum(b),
                    configurations=sum(x + y > 0 for x, y in zip(a, b, strict=True)),
                    allocations=experiment.count,
                    assignments=experiment.assignments,
                    log_lr=experiment.observed,
                    information=experiment.information,
                    reverse_kl=experiment.inverse,
                    affinity_floor=experiment.budget.affinity,
                    moment_ceiling=experiment.budget.moment,
                )
            )
    check(len(records) == len(groups) == 132, "Missing groups")
    return groups, records


def panels(mode, selection, *, resolution=300000):
    groups, records = prepare(mode, selection)
    libs = tuple(dict.fromkeys(r["library"] for r in records))
    out = []
    for label in (*libs, "pooled"):
        subset = [r for r in records if label in ("pooled", r["library"])]
        tests = [groups[r["library"], r["locus"]] for r in subset]
        res = ordering.summarize(tests, resolution=resolution)
        out.append(
            dict(
                selection=selection,
                condition=mode,
                library=label,
                fragments=sum(r["b6"] + r["cast"] for r in subset),
                raw=sum(r["raw"] for r in subset),
                loci=len({r["locus"] for r in subset}),
                zero_allele=sum(min(r["b6"], r["cast"]) == 0 for r in subset),
                **res,
            )
        )
    return out, records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    summary = []
    details = []
    for rule, mode in [("primary", s) for s in ("site", "pair", "burden", "total")] + [
        ("strict", "site"),
        ("additional", "site"),
    ]:
        rows, groups = panels(mode, rule)
        summary.extend(rows)
        details.extend(groups)
        for r in rows:
            print(
                f"{rule:10} {mode:6} {r['library']:6} {r['varying']:3} change, log ratio {r['log_lr']:+.4f}, upper {r['decimal_upper']:.4f}, estimated optimum [{r['numeric_low']:.4f},{r['numeric_high']:.4f}] tail [{r['tail_low']:.4f},{r['tail_high']:.4f}]",
                flush=True,
            )
    for name, rows in (("strains", summary), ("groups", details)):
        table(name, rows, args.write, directory=OUT)


if __name__ == "__main__":
    main()
