"""Grid and crop sensitivity on the SMFNet authors' 900 active demo regions.

Use their H5 reader and caller. Require the three published files byte for byte.
This optional check never downloads data.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from assess import assess, rows_summary, summaries
from dataset import OUT, panel
from stability import calls, coordinates
from vendor import call_states as paper

FILES = [
    ("ONT_mESC_acRegions.h5", "0a9e4e0022875ff835f7d1a05d7c4c00d4848f237a25dfc5dcc6b14894bba87a"),
    ("demo.fa", "0721d39ede018f6c26aa1fea7ac9142602d42131f313d52ca3119a743fb7d08b"),
    ("regions.tsv", "89f731f1c2c8df09b02e1c48004589ea48d481282f1d1a10db4052b3d52e32e9"),
]
LEFT = 33 + 512
RIGHT = LEFT + 1024


def expand(a, listed, grid):
    j = np.searchsorted(grid, listed)
    if not np.array_equal(grid[j], listed):
        raise ValueError("Can only expand a grid")
    out = np.full((len(a), len(grid)), -1, np.int8)
    out[:, j] = a
    return out


def comparison(one, two, ix):
    # One grid is a subset of the other. Include only direct size labels on
    # the smaller grid. Never flip a missing observation into a true zero.
    if not np.array_equal(one.raw, two.raw[:, ix]):
        raise AssertionError("Mismatch on shared columns")
    original = one.direct
    switch = original & (one.labels != two.labels[:, ix])
    other = switch & (two.labels[:, ix] >= 2)
    changed_set = original & (one.possible != two.possible[:, ix])
    local = original & (one.moving > 0)
    return dict(
        direct=original.sum(),
        with_label=original.any(1).sum(),
        changed=switch.sum(),
        changed_size=other.sum(),
        changed_rows=switch.any(1).sum(),
        changed_set=changed_set.sum(),
        fixed=one.supported.sum(),
        fixed_changed=(switch & one.supported).sum(),
        fixed_lost=(one.supported & ~two.supported[:, ix]).sum(),
        bracketed=local.sum(),
        bracketed_changed=(local & switch).sum(),
        bracketed_set_changed=(local & changed_set).sum(),
    )


def one_region(a, p, dna, existing=None):
    p = coordinates(p).astype(int)
    a = calls(a, len(p))
    inner = (p >= LEFT) & (p < RIGHT)
    valid = panel.assay(dna, 0, len(dna))
    extras = np.setdiff1d(p, valid)
    if len(dna) != 2114 or not np.isin(extras, [0, len(dna) - 1]).all():
        raise ValueError("Unrecognized demo layout")
    # Preserve any listed endpoints supported by context outside this FASTA.
    allp = np.union1d(p, valid)
    x = expand(a, p, allp)
    keep = (allp >= LEFT) & (allp < RIGHT)
    midp = allp[keep]
    raw = x[:, keep]
    if existing is not None and not (
        existing.ref.dna == dna[33:-33]
        and np.array_equal(midp - 33, existing.ref.sites)
        and np.array_equal(raw, existing.ref.observed)
    ):
        raise AssertionError("Existing panel mismatch")
    crop = assess(raw, midp)
    aligned = np.searchsorted(midp, p[inner])
    small = assess(a[:, inner], p[inner]) if inner.sum() != keep.sum() else crop
    expanded = comparison(small, crop, aligned)
    full = assess(x, allp)
    extended = comparison(crop, full, keep)
    if extended["bracketed_changed"] or extended["bracketed_set_changed"]:
        raise AssertionError("Additional context changed an internal run")
    by_input = dict(
        n_central=len(midp),
        n_full=len(allp),
        omitted=int(keep.sum() - inner.sum()),
        omitted_full=len(allp) - len(p),
        extra_ends=len(extras),
        unknown_bases=dna.count("N"),
    )
    return dict(
        **by_input,
        **rows_summary(crop),
        **{"grid_" + k: v for k, v in expanded.items()},
        **{"context_" + k: v for k, v in extended.items()},
    ), list(summaries(crop))


def demo(paths, out=OUT):
    import h5py

    for path, (name, digest) in zip(paths, FILES, strict=True):
        if panel.sha(path) != digest:
            raise ValueError(f"Expected original {name} with digest {digest}")
    h5, fasta, mapping = paths
    seqs = {f.split()[0]: "".join(f.split()[1:]).upper() for f in fasta.read_text().split(">")[1:]}
    with mapping.open(newline="") as f:
        keys = {
            r["demo_region"]: r
            for r in csv.DictReader(f, delimiter="\t")
            if r["file"] == FILES[0][0]
        }
    panel_ws = {w.label: w for w in panel.load()}
    totals, counts = [], []
    with h5py.File(h5) as f:
        for name, mat, pos, ids in paper.regions(f, "observed"):
            item = keys[name]
            chrom, offset = name.split(":")
            lo, hi = (int(x) - 1 for x in offset.split("-"))
            existing = panel_ws.get(item["original_region"])
            data, by_class = one_region(mat[:], pos[:], seqs[chrom][lo:hi], existing)
            if ids is None or ids.shape != (len(mat),):
                raise ValueError("Missing raw read index")
            data["unique_read_ids"] = len(set(ids[:]))
            info = dict(
                region=item["original_region"],
                source=name,
                split=item["split"],
                window=existing.name if existing else "",
                subset="panel" if existing else item["split"],
            )
            totals.append(dict(**info, **data))
            counts.extend(dict(**info, **m) for m in by_class)
    if (
        len(totals) != 900
        or len({t["region"] for t in totals}) != 900
        or sum(bool(t["window"]) for t in totals) != 110
    ):
        raise AssertionError("Unexpected region mapping")
    panel.save(out / "demo.csv", totals)
    panel.save(out / "demo_sizes.csv", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ["active_h5", "fasta", "mapping"]:
        parser.add_argument(k, type=Path)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    demo([args.active_h5, args.fasta, args.mapping], args.out)
