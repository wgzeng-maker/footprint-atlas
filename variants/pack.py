"""Extract predictions only from the checksum-pinned Atlas working archive."""

import argparse
import csv
import gzip
import re
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "whole"))
import panel  # noqa: E402

SOURCES = ["atlas/example", "atlas/pairings/example/long"]


def extract(archive, out):
    folds = []
    inputs = {
        path: digest
        for digest, path in (
            line.split("  ", 1)
            for line in (ROOT / "support/inputs.sha256").read_text().splitlines()
        )
    }
    for path in SOURCES:
        names = [f for f in inputs if f.startswith(path + "/")]
        panel.check(
            len(names) == (2 if path == SOURCES[0] else 3), "Missing manifest entry"
        )
        for name in names:
            panel.check(
                panel.sha(archive / name) == inputs[name],
                "Different source file " + name,
            )
        folds.extend(panel.load(archive / path))
    with gzip.open(ROOT / "visibility/results/screen.csv.gz", "rt") as f:
        known = {
            (r["window"], r["version"]): int(r["sites"]) for r in csv.DictReader(f)
        }
    items = []
    for w in sorted(folds, key=lambda t: t.name):
        panel.check(re.fullmatch("[RW][0-9]{2}", w.name), "Unexpected window")
        for t, s in sorted(w.samples.items()):
            if t != "WT":
                panel.check(
                    known.pop((w.name, t)) == len(s.sites), "Different allele list"
                )
                panel.check(
                    np.array_equal(s.sites, w.ref.sites), "Mismatched positions"
                )
            x = s.model[:192]
            panel.check(
                x.shape == (192, len(s.sites)) and np.isin(x, [0, 1]).all(),
                "Incomplete",
            )
            items.append(
                dict(
                    window=w.name,
                    version=t,
                    positions=panel.pack(s.sites),
                    calls=np.packbits(x, bitorder="little").tobytes().hex(),
                )
            )
    panel.check(not known and len(items) == 900, "Unexpected sample count")
    if out.exists():
        raise FileExistsError(out)
    panel.save(out, items)
    print(len(items), "sequence versions packed. Prediction calls only.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    extract(opts.archive, opts.out)
