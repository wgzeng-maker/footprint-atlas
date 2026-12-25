"""Import the two pinned SMFNet demonstration files and save compact row-level data.
No reference read names are written. Downloading is explicit, verified and in memory.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
from dataclasses import dataclass
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from project import (
    FILES,
    HERE,
    LEFT,
    RIGHT,
    calls,
    coordinates,
    expand,
    panel,
    paper,
    pinned,
)

HF = "https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/resolve/a96ada63892c4834156d5942abca198527293516/demo/"
ACTIVE, FASTA, MAPPING = FILES
BG = ("ONT_mESC_bgRegions.h5", "9b54fd7e20e2aacffcef1367fb80d21c767a0029d1254c8903bb54905f7734d7")
FILES_BY_GROUP = {"active": ACTIVE, "background": BG}
DATA = HERE / "inputs"


@dataclass
class Window:
    info: dict
    p: np.ndarray
    gc: np.ndarray
    x: np.ndarray
    index: np.ndarray

    @property
    def key(self):
        return self.info["region"]

    def validate(self):
        coordinates(self.p)
        calls(self.x, len(self.p))
        if not (
            len(self.gc) == len(self.p)
            and self.gc.dtype == bool
            and len(self.x) == len(self.index)
            and (np.diff(self.index) > 0).all()
            and len(self.p) >= 3
            and len(self.x) >= 2
            and self.p[0] >= 512
            and self.p[-1] < 1536
        ):
            raise ValueError("Unexpected input dimensions")


def content(spec, path, fetch):
    name, want = spec
    if path:
        data = Path(path).read_bytes()
    elif fetch:
        with urlopen(HF + name, timeout=120) as f:
            data = f.read(25000001)
    else:
        raise ValueError("Missing " + name + ". Supply local inputs or use --fetch.")
    if hashlib.sha256(data).hexdigest() != want:
        raise ValueError("Unexpected source digest for " + name)
    return data


def coord(region):
    chrom, s = region.split(":")
    left, right = map(int, s.split("-"))
    return chrom, left - 1, right - 1


def sources(active, background, fasta, mapping, fetch, group):
    seqs = {
        r.split()[0]: "".join(r.split()[1:]).upper()
        for r in content(FASTA, fasta, fetch).decode().split(">")[1:]
    }
    rows = list(
        csv.DictReader(io.StringIO(content(MAPPING, mapping, fetch).decode()), delimiter="\t")
    )
    project = {}
    for g, spec in FILES_BY_GROUP.items():
        records = {r["demo_region"]: r for r in rows if r["file"] == spec[0]}
        if len(records) != 900:
            raise ValueError("Expected 900 demo windows per group")
        project[g] = records
    raw = content(ACTIVE, active, fetch)
    alt = content(BG, background, fetch) if group == "background" else None
    return seqs, project, raw, alt


def overlapping(region, active_intervals):
    chrom, start, end = coord(region)
    return any(start < v and u < end for u, v in active_intervals.get(chrom, []))


def emit(data, seqs, lookup, group, excluded, active_intervals):
    import h5py

    found = set()
    with h5py.File(io.BytesIO(data), "r") as f:
        entries = {n: (a, p, ids) for n, a, p, ids in paper.regions(f, "observed")}
        if set(entries) != set(lookup[group]):
            raise ValueError("Unmatched HDF5 region IDs")
        for name in sorted(entries):
            raw, positions, ids = entries[name]
            src = lookup[group][name]
            region = src["original_region"]
            chrom, lo, hi = coord(name)
            dna = seqs[chrom][lo:hi]
            if len(dna) != 2114 or ids is None or len(ids) != len(raw):
                raise ValueError("Unrecognized record")
            p = coordinates(positions[:]).astype(int)
            a = calls(raw[:], len(p))
            keep = (p >= LEFT) & (p < RIGHT)
            targets = panel.assay(dna, LEFT, RIGHT)
            if not np.isin(p[keep], targets).all():
                raise ValueError("Unrecognized site in central crop")
            flags = dict(
                group=group,
                region=region,
                demo=name,
                chrom=coord(region)[0],
                source_split=src["split"],
                input_rows=len(a),
                eligible=len(targets),
                omitted=len(targets) - int(keep.sum()),
                shared_id=0,
                duplicate_local=0,
                duplicate_elsewhere=0,
                discordant=0,
                status="kept",
            )
            if group == "background" and overlapping(region, active_intervals):
                flags["status"] = "overlap"
            elif set(dna[LEFT - 1 : RIGHT + 1]) - set("ACGT"):
                flags["status"] = "unknown_dna"
            elif len(targets) < 3:
                flags["status"] = "too_few_sites"
            retained = []
            local = {}
            for j, key in enumerate(ids[:]):
                if not key:
                    raise ValueError("Empty read identifier")
                if key in local:
                    flags["duplicate_local"] += 1
                    if not np.array_equal(a[local[key]], a[j]):
                        flags["discordant"] += 1
                elif key in excluded:
                    flags["shared_id"] += 1
                elif key in found:
                    flags["duplicate_elsewhere"] += 1
                else:
                    retained.append(j)
                if key not in local:
                    local[key] = j
            if flags["status"] == "kept" and len(retained) < 2:
                flags["status"] = "too_few_rows"
            if flags["status"] != "kept":
                flags.update(rows=0)
                yield flags, None
                continue
            idx = np.asarray(retained)
            found.update(ids[:][idx])
            matrix = expand(a[idx][:, keep], p[keep], targets)
            flags.update(rows=len(idx))
            w = Window(
                flags, targets - 33, np.array([dna[k - 1] == "G" for k in targets]), matrix, idx + 1
            )
            w.validate()
            yield flags, w


def pack(w):
    # Only derived matrices, +1 coded per cell so 0=unknown. Four cells per byte.
    flat = w.x.reshape(-1).astype(np.int16) + 1
    flat = np.pad(flat, (0, (-len(flat)) % 4)).astype(np.uint8)
    b = np.sum(flat.reshape(-1, 4) * np.array([1, 4, 16, 64], np.uint8), axis=1, dtype=np.uint8)
    return b.tobytes()


def unpack(blob, rows, n):
    a = np.frombuffer(blob, np.uint8)
    size = rows * n
    if len(a) != (size + 3) // 4:
        raise ValueError("Truncated rows")
    x = ((a[:, None] >> np.array([0, 2, 4, 6], np.uint8)) & 3).reshape(-1)
    if x[size:].any() or (x == 3).any():
        raise ValueError("Unexpected encoded value")
    return x[:size].astype(np.int8).reshape(rows, n) - 1


def packet(w, f):
    meta = dict(info=w.info, p=w.p.tolist(), gc=w.gc.astype(int).tolist(), index=w.index.tolist())
    line = json.dumps(meta, sort_keys=True, separators=(",", ":")).encode() + b"\n"
    f.write(line)
    f.write(pack(w))


def read(path):
    with gzip.open(path, "rb") as f:
        while line := f.readline():
            entry = json.loads(line)
            info = entry["info"]
            p = np.array(entry["p"], int)
            n = info["rows"]
            x = unpack(f.read((len(p) * n + 3) // 4), n, len(p))
            w = Window(info, p, np.array(entry["gc"], bool), x, np.array(entry["index"], int))
            w.validate()
            yield w


def prepare(group, active=None, background=None, fasta=None, mapping=None, fetch=False, out=DATA):
    import h5py

    pinned()
    seqs, lookup, raw, alt = sources(active, background, fasta, mapping, fetch, group)
    intervals = {}
    excluded = set()
    if group == "background":
        for r in lookup["active"].values():
            chrom, lo, hi = coord(r["original_region"])
            intervals.setdefault(chrom, []).append((lo, hi))
        with h5py.File(io.BytesIO(raw), "r") as f:
            for ids in f["read_id"].values():
                excluded.update(ids[:])
    data = alt if group == "background" else raw
    out.mkdir(parents=True, exist_ok=True)
    records = []
    blob = io.BytesIO()
    with gzip.GzipFile(filename="", fileobj=blob, mode="wb", compresslevel=6, mtime=0) as f:
        for flags, w in emit(data, seqs, lookup, group, excluded, intervals):
            records.append(flags)
            if w is not None:
                packet(w, f)
    target = out / (group + ".bin.gz")
    review = out / (group + ".csv")
    if target.exists() or review.exists():
        raise FileExistsError("Choose a fresh destination")
    with target.open("xb") as f:
        f.write(blob.getvalue())
    panel.save(review, records)
    print(
        group,
        len(records),
        "windows",
        sum(r["rows"] for r in records),
        "retained rows",
        target.stat().st_size,
        "bytes",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    for key in ("active", "background", "fasta", "mapping"):
        cli.add_argument("--" + key, type=Path)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--out", type=Path, default=DATA)
    prepare(**vars(cli.parse_args()))
