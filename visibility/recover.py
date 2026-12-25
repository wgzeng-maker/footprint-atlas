"""Optional rebuild from mapped fragments. Offline analysis starts from inputs/ instead."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
from collections import defaultdict
from pathlib import Path

from records_io import (
    LIBS,
    VERSIONS,
    OBSERVED,
    Site,
    check,
    digest,
    dual,
    restrict,
    gch,
    load,
    read_csv,
    write_csv,
)

SOURCES = {
    "mapped82.gz": "30856f5fb853e424080a2f498022a882f503bcbcf4b6c67effc190fefc161381",
    "mapped87.gz": "e943d0e4e642bf5ffee458a1374fa0f2584d1f0c2184920fa519aee29439453d",
    "mapped84.gz": "13c7be0148f304365387320a9ad02b5c2d9e26f3d42d819b06c41683987980ba",
    "mapped85.gz": "7cb7e9c7eaaeb1ae072af3ac573185599f17f8e661413e68a85369392afcc1a6",
    "input.npz": "1ae26860a7dee3ad5229bfae877de650eb84e1e49f9b8404e52473fc7f605e94",
    "loci.csv": "dc926ff1c643d553b726eaec1ca45679e77b8ce0203574c5767e94124d012244",
    "uniq": "00489cb8c7e3d91f167e623b7595c3c560115c5c90987d128b40daeeacee20ed",
}
# SHA-256 of the uncompressed, earlier common-site table, including control flags and IDs.
BASELINE = "403aeb05ada648bf3404237972dad8cd1fd06f2596cf7334d9b2b890cee7d1b3"

COMP = str.maketrans("ACGTN", "TGCAN")


def readout(s, n, tag, version, seq, unique, m):
    check(len(s) == 2 * m, "Wrong mate length")
    x, y = s[:m], s[m:].translate(COMP)[::-1]
    z = x[: n // 2] + y[m - n + n // 2 :] if n <= 2 * m else x + "-" * (n - 2 * m) + y

    def agree(i):
        return not n - m <= i < m or x[i] == y[i - n + m]

    if z[tag] != seq[version][1024] or z.count("N") > 2 or not agree(tag):
        return None
    native = [st[1024 - tag : 1024 - tag + n] for st in seq]
    errors = [
        sum(
            b not in "N-" and a != b and (a, b) != ("C", "T")
            for a, b in zip(st, z, strict=True)
        )
        for st in native
    ]
    if errors[version] > min(4, errors[1 - version]):
        return None
    for start, mate in ((0, x), (n - m, y)):
        seeds = 0
        for i in range(5, m - 23, 24):
            word = mate[i : i + 24].replace("C", "T")
            if word in unique and all(
                word == st[start + i : start + i + 24].replace("C", "T")
                for st in native
            ):
                seeds += 1
        if seeds < 2:
            return None
    usable = {
        i - tag: OBSERVED[z[i] == "T"]
        for i in range(5, n - 5)
        if z[i] in "CT" and agree(i)
    }
    return errors[version], errors[version] <= 1 and "N" not in z, usable


def recover(folder, output):
    import numpy as np

    for f, expected in SOURCES.items():
        check(digest(folder / f) == expected, "Unexpected source file " + f)
    meta = list(read_csv(folder / "loci.csv"))
    with (folder / "uniq").open() as f:
        unique = {word for word, count in map(str.split, f) if count == "1"}
    sites, controls, seq = {}, {}, {}
    bins = defaultdict(list)
    with np.load(folder / "input.npz", allow_pickle=False) as data:
        for k, row in enumerate(meta):
            tag0 = int(row["pos"])
            for b in range((tag0 - 400) // 500, (tag0 + 400) // 500 + 1):
                bins[int(row["chrom"]), b].append((k, tag0))
            controls[k] = set(map(int, data["s" + str(k)] - 1024))
            seq[k] = tuple(
                "".join("ACGT"[v] for v in strand) for strand in data["d" + str(k)]
            )
            check({st[1024] for st in seq[k]} == {"A", "G"}, "Expected marker")
            sites[k] = []
            for j in range(512, 1536):
                t = tuple(st[j - 1 : j + 2] for st in seq[k])
                if any(map(gch, t)):
                    sites[k].append(Site(j - 1024, t, j - 1024 in controls[k]))

    found = []
    panel = np.zeros((len(meta), 4, 2, 16), dtype=int)
    tight_panel = np.zeros_like(panel)
    for lib, run in enumerate((84, 85, 82, 87)):
        m = 150 if lib < 2 else 100
        seen = set()
        with gzip.open(folder / f"mapped{run}.gz", "rt") as reads:
            for raw in reads:
                _, a, b, s = raw.split()
                a, b = int(a), int(b)
                n = b - a + m
                if a > 0 or not m + 5 <= n <= 2 * m + 100 or (a, b) in seen:
                    continue
                seen.add((a, b))
                chrom, high = divmod(abs(a) + 23, 200000000)
                for k, tag0 in bins.get((chrom, high // 500), ()):
                    tag = high - tag0
                    if not 8 <= tag < n - 8:
                        continue
                    for v in (0, 1):
                        hit = readout(s, n, tag, v, seq[k], unique, m)
                        if hit is None:
                            continue
                        err, tight, calls = hit
                        if not controls[k].issubset(calls):
                            if (
                                lib >= 2
                                and sum(
                                    site.shared and site.pos in calls
                                    for site in sites[k]
                                )
                                >= 2
                            ):
                                found.append((k, lib, v, n, tag, err, tight, calls))
                            continue
                        code = int(
                            "".join(
                                str(OBSERVED.index(calls[p]))
                                for p in sorted(controls[k])
                            ),
                            2,
                        )
                        panel[k, lib, v, code] += 1
                        tight_panel[k, lib, v, code] += int(tight)
                        found.append((k, lib, v, n, tag, err, tight, calls))
    if (folder / "panel.npy").exists():
        old = np.load(folder / "panel.npy", allow_pickle=False)
        check(
            np.array_equal(panel, old[2]) and np.array_equal(tight_panel, old[3]),
            "Four-site mismatch",
        )
    keep = set(np.flatnonzero(panel[:, :2].sum(-1).min((1, 2)) >= 3))
    check(len(keep) == 66, "Unexpected panel")
    export(meta, sites, output, found, keep, "")
    combined = {}
    for k in keep:
        combined[k] = []
        for j in range(512, 1536):
            tri = tuple(st[j - 1 : j + 2] for st in seq[k])
            if any(map(dual, tri)):
                combined[k].append(Site(j - 1024, tri, j - 1024 in controls[k], "dual"))
    export(meta, combined, output, found, keep, "dual_")
    check(
        restrict(load(output, "dual"), "gch") == load(output),
        "Original measurements changed",
    )


def export(meta, sites, output, found, keep, prefix):
    rows = []
    original = io.StringIO(newline="")
    out = csv.writer(original, lineterminator="\n")
    out.writerow("k lib allele length tag errors pos y core id".split())
    for k, lib, v, n, j, err, tight, calls in found:
        if k not in keep:
            continue
        marks = []
        for site in sites[k]:
            p = site.pos
            if not 5 <= j + p < n - 5:
                marks.append("~")
            elif not site.available(v):
                marks.append(".")
            else:
                marks.append(calls.get(p, "?"))
            if lib < 2 and site.shared and marks[-1] in OBSERVED:
                out.writerow(
                    (
                        k,
                        lib,
                        v,
                        n,
                        j,
                        err,
                        p,
                        OBSERVED.index(marks[-1]),
                        int(site.core),
                        len(rows),
                    )
                )
        rows.append(
            (
                k,
                len(rows),
                LIBS[lib],
                VERSIONS[v],
                n,
                j,
                err,
                int(tight),
                "".join(marks),
            )
        )
    primary = sum(r[2] in LIBS[:2] for r in rows)
    check(primary == 2645, "Wrong number of fragments")
    check(
        prefix or hashlib.sha256(original.getvalue().encode()).hexdigest() == BASELINE,
        "Earlier table does not reproduce",
    )
    write_csv(
        output / (prefix + "sites.csv.gz"),
        "locus chr tag0 offset B6 CAST core",
        (
            (k, meta[k]["chrom"], meta[k]["pos"], s.pos, *s.triplets, int(s.core))
            for k in sorted(keep)
            for s in sites[k]
        ),
    )
    write_csv(
        output / (prefix + "fragments.csv.gz"),
        "locus fragment library version length tag errors tight calls",
        rows,
    )
    print(
        f"{prefix or 'GCH'}   {len(keep)} loci, {primary} primary and {len(rows) - primary} other fragments. {original.getvalue().count(chr(10)) - 1} shared calls."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "staging",
        type=Path,
        help="Directory with mapped82/84/85/87, input.npz, loci.csv and uniq",
    )
    parser.add_argument(
        "output", type=Path, help="New directory for the two compact input files"
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    recover(args.staging, args.output)
