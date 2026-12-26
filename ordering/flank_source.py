"""Per-motif histograms of four marks on the same molecule. No read identifiers."""

import argparse
import csv
import gzip
import io
from pathlib import Path

import numpy as np

from activation.extract import require
from exposure import panel, panel_reads, reads, recount
from expression.source import content
from mixtures import availability_source, partial, time_source, time_reads
from .reporters import TIMES, WIDTHS

FILE = Path(__file__).resolve().with_name("four.csv.gz")


def layouts(ref):
    grids = dict(zip(panel.DESIGNS, panel_reads.prepare(ref)[2], strict=True))
    out = {}
    for (b, n), motifs in availability_source.landmarks(ref).items():
        common = set(map(int, grids[1, n])) & set(map(int, grids[2, n]))
        local = [v[2] for v in motifs]
        require(
            all(set(x).issubset(grids[b, n]) for x in local), "Unobserved probe in grid"
        )
        out[b, n] = {"nearest": local}
        if b:
            stable = []
            for _, (left, right), *_ in motifs:
                require({left, right} <= common, "Missing shared target")
                lft = max(i for i in common if i < left)
                rgt = min(i for i in common if i > right)
                stable.append((lft, left, right, rgt))
            require(local[0] == stable[0], "First-site control")
            out[b, n]["shared"] = stable
    for n in WIDTHS:
        require(
            out[1, n]["shared"] == out[2, n]["shared"], "Different shared landmarks"
        )
    return out


def collect(row, ref, directory=None):
    plan = layouts(ref)
    prior = {
        (r["method"], int(r["background"]), int(r["sites"])): r
        for r in time_reads.stored()
        if r["run"] == row["run"]
    }
    labels = {}
    for d, views in plan.items():
        labels[d] = [
            (v, i + 1, probes) for v, s in views.items() for i, probes in enumerate(s)
        ]
    records = {
        (method, d): np.zeros((len(k), 81), np.int64)
        for d, k in labels.items()
        for method in panel_reads.RULES
    }

    def observe(i, method, block, grid, neutral):
        d = panel.DESIGNS[i]
        if d not in labels:
            return
        _, keep = reads.conversion(block[:, neutral])
        c = block[keep][:, [z[2] for z in labels[d]]]
        digits = np.where(c == reads.C, 0, np.where(c == reads.T, 1, 2))
        code = digits @ np.array([27, 9, 3, 1])
        y = records[method, d]
        for k, v in enumerate(code.T):
            y[k] += np.bincount(v, minlength=81)

    rows = []
    raw = list(recount.pair(row, directory))
    for entry in panel_reads.analyze(row, *raw, ref, observe=observe):
        d = entry["background"], entry["sites"]
        if d not in plan:
            continue
        method = entry["method"]
        previous = prior[method, *d]
        require(
            all(str(entry[k]) == previous[k] for k in panel_reads.FIELDS),
            "Assignment changed",
        )
        for (v, i, (a, b, c, e)), hist in zip(
            labels[d], records[method, d], strict=True
        ):
            require(hist.sum() == entry["converted"], "Lost reads")
            rows.append(
                dict(
                    series=row["series"],
                    minute=int(row["minute"]),
                    rep=int(row["rep"]),
                    method=method,
                    background=d[0],
                    sites=d[1],
                    motif=i,
                    layout=v,
                    left=b - a,
                    right=e - c,
                    converted=entry["converted"],
                    cells="|".join(map(str, hist)),
                )
            )
    require(len(rows) == 260, "Missing per-site aggregate")
    return rows


def reduced():
    """Independent prior table at both inner positions, retaining the missing symbol."""
    data = {}
    for r in partial.stored():
        n, t = int(r["sites"]), int(r["minute"])
        if n not in WIDTHS or t not in TIMES:
            continue
        k = r["series"], t, int(r["rep"]), r["method"], int(r["background"]), n
        z = np.zeros((n, 9), dtype=np.int64)
        for cell in r["cells"].split("|"):
            x, num = cell.split(".")
            value = int(x, 16) // 27
            for i in reversed(range(n)):
                value, index = divmod(value, 9)
                z[i, index] += int(num)
        require(
            k not in data and np.all(z.sum(1) == int(r["converted"])), "Probe mismatch"
        )
        data[k] = z
    require(len(data) == 192, "Incomplete panel")
    return data


def validate(data, ref=None):
    raw = reduced()
    seen = set()
    views = layouts(ref) if ref else None
    common = {}
    for r in data:
        n, t, b, i = map(int, (r["sites"], r["minute"], r["background"], r["motif"]))
        k = r["series"], t, int(r["rep"]), r["method"], b, n
        v = r["layout"]
        key = (*k, i, v)
        require(
            k in raw
            and key not in seen
            and 1 <= i <= n
            and (v == "nearest" or (b and v == "shared")),
            "Unexpected probe table",
        )
        seen.add(key)
        hist = np.array(r["cells"].split("|"), dtype=np.int64)
        require(
            hist.shape == (81,)
            and min(hist) >= 0
            and hist.sum() == int(r["converted"])
            and np.array_equal(hist.reshape(3, 9, 3).sum((0, 2)), raw[k][i - 1]),
            "Four-probe marginal mismatch",
        )
        gaps = int(r["left"]), int(r["right"])
        require(
            min(gaps) > 0
            and common.setdefault((n, i, v, b if v == "nearest" else None), gaps)
            == gaps,
            "Nonuniform spacing",
        )
        if views:
            a, lft, rgt, d = views[b, n][v][i - 1]
            require(gaps == (lft - a, d - rgt), "Wrong gap coordinates")
        if b and i == 1:
            require(
                gaps == (6, 3)
                and common.setdefault((*k, "first"), r["cells"]) == r["cells"],
                "First probes disagree",
            )
    require(len(seen) == 2080, "Missing motif tables")


def read():
    with gzip.open(FILE, "rt", encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    validate(rows)
    return rows


def rebuild(fasta, cache=None, directory=None):
    rows = []
    ref = fasta.read_bytes()
    for r in time_source.libraries():
        if int(r["minute"]) not in TIMES:
            continue
        dest = None if cache is None else cache / (r["run"] + ".counts.gz")
        if dest is not None and dest.exists():
            block = list(
                csv.DictReader(
                    io.StringIO(gzip.decompress(dest.read_bytes()).decode("ascii"))
                )
            )
        else:
            print("Reading", r["run"], flush=True)
            block = collect(r, ref, directory)
            if dest:
                dest.write_bytes(gzip.compress(content(block), mtime=0))
        print(r["run"], len(block), "histograms", flush=True)
        rows.extend(block)
    validate(rows, ref)
    return content(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fasta", type=Path, help="Rebuild from the reference and paired libraries"
    )
    p.add_argument(
        "--directory", type=Path, help="Optional local directory of paired FASTQs"
    )
    p.add_argument(
        "--cache",
        type=Path,
        help="Optional scratch directory to resume an interrupted recount",
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if (args.write or args.directory or args.cache) and not args.fasta:
        p.error("--fasta is required when rebuilding")
    if args.fasta:
        if args.cache:
            args.cache.mkdir(exist_ok=True, parents=True)
        data = rebuild(args.fasta, args.cache, args.directory)
        if args.write:
            FILE.write_bytes(gzip.compress(data, mtime=0))
        require(gzip.decompress(FILE.read_bytes()) == data, "Saved counts disagree")
    rows = read()
    print(len(rows), "histograms agree with both-edge counts")


if __name__ == "__main__":
    main()
