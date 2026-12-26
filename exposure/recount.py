"""Verify paired source downloads and rebuild regional counts one run at a time."""

import argparse
import csv
import gzip
import hashlib
from http.client import IncompleteRead, RemoteDisconnected
from pathlib import Path
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from activation.extract import require
from expression.source import content
from . import reads
from .source import ROOT, REFERENCE, library_table

SHAPE = (8, 14, 15, 20)
FILES = ("quality", "histograms")
MODES = ("full", "unique")


def bins(q, n):
    return "|".join(map(str, np.bincount(q, minlength=n)))


def distinct(x):
    """Collapse identical complete patterns across all 53 assay positions."""
    width = x.shape[1]
    flat = np.ascontiguousarray(x, dtype=np.int8).view(f"V{width}").ravel()
    return np.unique(flat).view(np.int8).reshape(-1, width)


def summarize(row, n, results):
    quality, counts = [], []
    require(n == int(row["pairs"]), "Pair count mismatch")
    for method in reads.METHODS:
        qc, y = results[method]
        record = dict(
            run=row["run"],
            method=method,
            pairs=n,
            **dict(zip(reads.QC, qc, strict=True)),
        )
        known = y >= 0
        require(
            len(y) == record["converted"]
            and known.all(axis=1).sum() == record["complete"],
            "Calls",
        )
        joint = known[:, reads.D | reads.G].all(axis=1)
        record["joint"] = int(joint.sum())
        for group, mask in [("down", reads.D), ("gap", reads.G)]:
            cols = y[:, mask]
            lo = (cols == 1).sum(axis=1)
            hi = (cols != 0).sum(axis=1)
            for what, arr in [("lo", lo), ("hi", hi), ("joint", lo[joint])]:
                record[f"{group}_{what}"] = bins(arr, mask.sum() + 1)
        record["called"] = "|".join(map(str, known.sum(axis=0)))
        record["marks"] = "|".join(map(str, (y == 1).sum(axis=0)))
        quality.append(record)
        base = y[known.all(axis=1)]
        for mode in MODES:
            x = base if mode == "full" else distinct(base)
            s = {k: x[:, sel].sum(axis=1) for k, sel in reads.GROUPS.items()}
            code = np.ravel_multi_index(
                (s["down"], s["gap"], s["edge"], s["outer"] - s["down"]), SHAPE
            )
            counts.append(
                dict(
                    run=row["run"],
                    method=method,
                    mode=mode,
                    rows=len(x),
                    marks="|".join(map(str, x.sum(axis=0))),
                    core=bins(s["core"], 4),
                    far=bins(s["far"], 10),
                    counts=bins(code, np.prod(SHAPE)),
                )
            )
    return quality, counts


def download(url, size=None, attempts=5):
    """Keep partial mates in memory. A server ignoring Range must start over."""
    data = bytearray()
    explicit = False
    for attempt in range(attempts):
        if attempt:
            sleep(2**attempt)
        offset = len(data) if size else 0
        headers = {"Range": f"bytes={offset}-"} if offset else {}
        if explicit:
            headers = {"Range": f"bytes={offset}-{size - 1}"}
        location = url + "?download=1" if explicit else url
        try:
            with urlopen(Request(location, headers=headers), timeout=120) as f:
                if f.status == 206:
                    require(
                        size is not None
                        and f.headers.get("Content-Range")
                        == f"bytes {offset}-{size - 1}/{size}",
                        "Unexpected partial response",
                    )
                else:
                    require(f.status == 200, "Unexpected HTTP response")
                    data.clear()
                while chunk := f.read(1 << 18):
                    data.extend(chunk)
                if size is None or len(data) == size:
                    return bytes(data)
                require(len(data) < size, "Long response")
        except HTTPError as exc:
            if exc.code == 416 and offset and attempt + 1 < attempts:
                # A mirror can keep returning the same short prefix. Ask
                # ENA for the explicit full range and still verify the MD5.
                explicit = url.startswith(
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/"
                ) and url.endswith(".fastq.gz")
                data.clear()
                continue
            if (
                exc.code not in (408, 429, 500, 502, 503, 504)
                or attempt + 1 == attempts
            ):
                raise
        except (
            IncompleteRead,
            RemoteDisconnected,
            TimeoutError,
            ConnectionError,
            URLError,
        ):
            if attempt + 1 == attempts:
                raise
    raise OSError("Truncated file")


def pair(row, directory=None):
    for j in (1, 2):
        url = row[f"url{j}"]
        require(
            url.startswith("https://ftp.sra.ebi.ac.uk/vol1/fastq/")
            and url.endswith("/" + row["run"] + f"_{j}.fastq.gz"),
            "Incorrect source",
        )
        raw = (
            download(url, int(row[f"bytes{j}"]))
            if directory is None
            else (directory / url.split("/")[-1]).read_bytes()
        )
        require(
            len(raw) == int(row[f"bytes{j}"])
            and hashlib.md5(raw, usedforsecurity=False).hexdigest() == row[f"md5_{j}"],
            "ENA checksum",
        )
        yield raw


def recount(row, ref, directory=None):
    first, second = pair(row, directory)
    return summarize(row, *reads.data(first, second, ref, row["study"]))


def stored(name):
    with gzip.open(ROOT / (name + ".csv.gz"), "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def finish(blocks, write=False):
    for name, rows in zip(FILES, blocks, strict=True):
        path = ROOT / (name + ".csv.gz")
        if write:
            path.write_bytes(gzip.compress(content(rows), mtime=0))
        require(
            gzip.decompress(path.read_bytes()) == content(rows),
            f"Recount differs for {name}",
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    side = p.add_mutually_exclusive_group(required=True)
    side.add_argument("--directory", type=Path)
    side.add_argument("--download", action="store_true")
    p.add_argument("--run", help="Verify a single run")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = library_table()
    if args.run:
        rows = [r for r in rows if r["run"] == args.run]
        require(
            len(rows) == 1 and not args.write,
            "Single run requires an existing record and cannot overwrite totals",
        )
    ref = (
        download(REFERENCE)
        if args.download
        else (args.directory / "opJS45.amplicon.fa").read_bytes()
    )
    blocks = ([], [])
    for row in rows:
        result = recount(row, ref, args.directory)
        for name, out, part in zip(FILES, blocks, result, strict=True):
            out.extend(part)
            if not args.write:
                subset = [v for v in stored(name) if v["run"] == row["run"]]
                require(
                    subset and content(subset) == content(part),
                    f"Recount differs in {name} for " + row["run"],
                )
        print(row["run"], row["pairs"], "pairs checked", flush=True)
    if not args.run:
        finish(blocks, args.write)


if __name__ == "__main__":
    main()
