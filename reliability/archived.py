"""Extract only the 32 frozen links from the earlier local simulation archive."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from project import HERE, ROOT, panel, pinned

PAIR_SHA = "325964401a33188d2c1364b7bcbee0d85d6337b5fd6a8164268c4041d1da5fac"
LINKS = HERE / "inputs" / "candidates.csv.gz"
TAIL = HERE / "inputs" / "additional.csv.gz"


def encode(x, n=128):
    if n <= 0 or n % 8 or len(x) != n or not np.isin(x, [0, 1]).all():
        raise ValueError(
            "Require the specified complete block, in multiples of eight draws"
        )
    return np.packbits(x, bitorder="little").tobytes().hex()


def decode(text, width, n=128):
    if n <= 0 or n % 8 or len(text) != n * width // 4:
        raise ValueError("Invalid archive width")
    return (
        np.unpackbits(
            np.frombuffer(bytes.fromhex(text), dtype=np.uint8), bitorder="little"
        )
        .astype(np.int8)
        .reshape(n, width)
    )


def extract(out, additional=False):
    from dataset import check_inputs

    pinned()
    if not (ROOT / "atlas/example/reads.json").is_file():
        raise FileNotFoundError(
            "Re-extraction requires the original simulation archive. The public snapshot "
            "includes the extracted inputs. Use python3 reliability/run.py to verify them."
        )
    check_inputs()
    path = ROOT / "support" / "results" / "pairs.csv"
    if panel.sha(path) != PAIR_SHA:
        raise ValueError("Changed previous link table")
    by_name = {w.name: w for w in panel.load()}

    def rows():
        for r in panel.read(path):
            if r["consistent"] != "1":
                continue
            w = by_name[r["window"]]
            s = w.samples[r["version"]]
            if not np.array_equal(w.ref.sites, s.sites):
                raise AssertionError("Different grid")
            if additional:
                n = min(len(w.ref.model), len(s.model)) - 192
                if n != int(r["extra_n"]):
                    raise ValueError("Different history of additional draws")
                if n:
                    yield dict(
                        window=w.name,
                        version=s.name,
                        n=n,
                        positions=panel.pack(s.sites),
                        original=encode(w.ref.model[192 : 192 + n], n),
                        edited=encode(s.model[192 : 192 + n], n),
                    )
                continue
            details = {
                k: r[k]
                for k in "window version changes left right x nx y ny delta holm_p".split()
            }
            yield details | dict(
                positions=panel.pack(w.ref.sites),
                original=encode(w.ref.model[64:192]),
                edited=encode(s.model[64:192]),
            )

    data = list(rows())
    if len(data) != (5 if additional else 32):
        raise ValueError("Wrong number of saved candidates")
    if out.exists():
        raise FileExistsError(out)
    panel.save(out, data)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--additional", action="store_true")
    args = cli.parse_args()
    try:
        extract(args.out or (TAIL if args.additional else LINKS), args.additional)
    except FileNotFoundError as exc:
        cli.error(str(exc))
