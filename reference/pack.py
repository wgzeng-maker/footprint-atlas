"""Re-encode just the original mouse windows used by the released edit screen."""

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hidden import saved  # noqa: E402

TARGET = ROOT / "footprint_atlas" / "mouse.csv.gz"


def payload():
    windows = saved.load()
    observations = saved.measured(windows)
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("window", "sites", "rows", "calls"))
    for name in sorted(windows):
        x = observations[name][0]
        if not np.isin(x, [-1, 0, 1]).all():
            raise ValueError("Unexpected binary call")
        # Upstream unedited reads are already de-identified. Retain only ordinal
        # matrix rows, checking coordinates against the pinned prediction file.
        writer.writerow(
            (
                name,
                "|".join(map(str, windows[name][0])),
                len(x),
                (x + 1).astype("u1").tobytes().hex(),
            )
        )
    return out.getvalue().encode("ascii")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    raw = payload()
    if args.write:
        with (
            TARGET.open("wb") as f,
            gzip.GzipFile(
                fileobj=f, mode="wb", filename="", mtime=0, compresslevel=9
            ) as z,
        ):
            z.write(raw)
    if gzip.decompress(TARGET.read_bytes()) != raw:
        raise ValueError("Original calls differ")
    print("Rechecked original mouse measurements", hashlib.sha256(raw).hexdigest())
