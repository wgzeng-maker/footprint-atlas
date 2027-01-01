"""Directly replay all training subsets with block matrices in batches."""

from itertools import islice, combinations
from math import comb
import numpy as np

from footprint_atlas import data as source
from footprint_atlas.within_scan import supplements
from .study import OUT, data, require
from .prediction import FORECAST
from .split import SIZES


def hist(x, i, j):
    values = 2 * x[:320, i] + x[:320, j]
    return np.stack([(values == k).reshape(20, 16).sum(1) for k in range(4)], axis=1)


def direct(train, check):
    def contrast(matrix):
        x, y = matrix[..., :4], matrix[..., 4:]
        n = x.sum(axis=-1)

        def p(z):
            a, b, c, d = np.moveaxis(z, -1, 0)
            return ((a + b) * (a + c) + (c + d) * (b + d)) / n**2

        observed = (y[..., 0] + y[..., 3] - x[..., 0] - x[..., 3]) / n
        return observed, p(y) - p(x)

    pair, ind = contrast(train)
    actual = contrast(check)[0]
    return np.stack(
        [
            actual**2,
            (ind - actual) ** 2,
            (pair - actual) ** 2,
            ((pair + ind) / 2 - actual) ** 2,
        ],
        axis=-1,
    )


def verify():
    blocks = source.checked(source.files("archive"), "predicted")
    more = supplements(blocks)
    by = {w.name: w for w in blocks}
    values = {}
    for r in data(OUT / "split_links.csv.gz"):
        key = r["edit"], int(r["left"]), int(r["right"])
        values.setdefault(key, {})[int(r["blocks"])] = np.array(
            [float(r[k]) for k in FORECAST]
        )
    table = []
    selection = []
    for edit, left, right in values:
        w, t = edit.split("-")
        i, j = np.searchsorted(by[w].positions[t], [left, right])
        stages = [hist(more[w][tag], i, j) for tag in ("WT", t)]
        table.append(np.hstack(stages))
        choice = [
            np.bincount(2 * x[64:192, i] + x[64:192, j], minlength=4)
            for x in (by[w].predictions[tag] for tag in ("WT", t))
        ]
        selection.append(np.concatenate(choice))
    m = len(values)
    mat = np.stack(table, axis=1).astype(float)
    full = mat.sum(axis=0)

    def expected(n):
        return np.stack([z[n] for z in values.values()])

    require(
        np.allclose(
            10000 * direct(np.array(selection, float), full),
            expected(0),
            rtol=0,
            atol=1e-7,
        ),
        "Screen mismatch",
    )
    total = 0
    for size in SIZES:
        choices = combinations(range(20), size)
        seen = 0
        sums = np.zeros((m, 4))
        while part := list(islice(choices, 1024)):
            mask = np.zeros((len(part), 20))
            mask[np.arange(len(part))[:, None], np.array(part)] = 1
            train = (mask @ mat.reshape(20, -1)).reshape(len(part), m, 8)
            sums += direct(train, full - train).sum(axis=0)
            seen += len(part)
        require(
            seen == comb(20, size)
            and np.allclose(10000 * sums / seen, expected(size), atol=1e-7, rtol=0),
            "A split differs",
        )
        print(f"{size:>3} blocks    {seen:>7,} subsets    {m} links", flush=True)
        total += seen
    print(
        f"Checked four forecasts at each of {m * total:,} link and subset combinations."
    )


if __name__ == "__main__":
    verify()
