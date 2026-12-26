"""Portable aggregate records. Per-position counts are histograms without row keys."""

import csv
import gzip
import io
from collections import Counter
from pathlib import Path
from footprint_atlas.patch_bounds import Tally, Block

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
ORDER = (
    "pilot_ref",
    "pilot_alt",
    "forward_ref",
    "forward_alt",
    "reverse_ref",
    "reverse_alt",
)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pack(data):
    tally, blocks = data
    parts = [f"{tally.n}:{tally.lo}:{tally.hi}"]
    for block in blocks:
        hist = Counter((s.lo, s.hi) for s in block.sites)
        parts.append(
            f"{block.k}@"
            + ".".join(f"{a}:{b}:{n}" for (a, b), n in sorted(hist.items()))
        )
    return "/".join(parts)


def unpack(code):
    tag, *blocks = code.split("/")
    total = Tally(*map(int, tag.split(":")))
    parts = []
    for part in blocks:
        k, body = part.split("@")
        sites = []
        for column in body.split("."):
            lo, hi, n = map(int, column.split(":"))
            require(1 <= n <= 1024, "Site multiplicity")
            sites.extend([Tally(total.n, lo, hi)] * n)
        parts.append(Block(int(k), tuple(sites)))
    result = total, tuple(parts)
    require(pack(result) == code, "Noncanonical aggregate")
    return result


def data(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def emit(name, records, write=False, directory=OUT):
    records = list(records)
    dest = directory / name
    out = io.StringIO(newline="")
    w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
    w.writeheader()
    for r in records:
        require(r.keys() == records[0].keys(), "Unexpected row schema")
        w.writerow(r)
    body = out.getvalue().encode("ascii")
    compressed = dest.suffix == ".gz"
    if write:
        directory.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(
            gzip.compress(body, compresslevel=9, mtime=0) if compressed else body
        )
    else:
        raw = dest.read_bytes()
        require(
            (gzip.decompress(raw) if compressed else raw) == body, f"{name} differs"
        )
    print(f"{name}    {len(records)} rows", flush=True)
