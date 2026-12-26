"""Keep the exhaustive search isolated from the evaluation molecules."""

from collections import Counter
from contextlib import contextmanager
from itertools import combinations
from math import comb, log, prod, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from footprint_atlas.core import check

HERE = Path(__file__).resolve().parent
BANDS = ("spaced", "nearby")
RULES = ("peak", "balanced", "center")


def rank(a, b):
    def odds(h):
        return prod(2 * h[i] + 1 for i in (1, 2, 4, 7)), prod(
            2 * h[i] + 1 for i in (0, 3, 5, 6)
        )

    u, v = odds(a)
    x, y = odds(b)
    log_ratio = log((x * v) / (y * u))
    score = log_ratio / sqrt(sum(1 / (k + 0.5) for k in (*a, *b)))
    return int(abs(score) * 1e9 + 0.5), (x * v > y * u) - (x * v < y * u)


def hist(values, indices):
    sub = values[:, indices]
    live = sub[(sub >= 0).all(axis=1)]
    return tuple(np.bincount(live @ np.array([4, 2, 1]), minlength=8).tolist())


def verify(words):
    m = np.asarray(words)
    check(
        m.ndim == 2 and m.shape[0] == 16 and np.isin(m, (0, 1)).all(),
        "Need 16 complete pilot rows",
    )
    return (1 << np.arange(16)) @ m.astype(np.int64)


def prompt(pos, x, y):
    a, b = verify(x), verify(y)
    check(
        3 <= len(pos) <= 1024 and len(a) == len(pos) == len(b), "Inconsistent lengths"
    )
    check(
        np.issubdtype(np.asarray(pos).dtype, np.integer)
        and np.all(np.diff(np.asarray(pos, dtype=int)) > 0)
        and -512 <= int(pos[0])
        and int(pos[-1]) < 512,
        "Invalid offsets",
    )
    return (
        str(len(pos))
        + "\n"
        + "".join(f"{k} {u} {v}\n" for k, u, v in zip(pos, a, b, strict=True))
    )


@contextmanager
def binary():
    with TemporaryDirectory() as d:
        exe = Path(d) / "sweep"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-Wall",
                "-Wextra",
                "-pedantic",
                str(HERE / "search.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        yield exe


def scan(exe, pos, x, y):
    raw = subprocess.run(
        [str(exe)],
        input=prompt(pos, x, y),
        text=True,
        capture_output=True,
        check=True,
        timeout=120,
    )
    result = {}
    for name, row in zip(BANDS, raw.stdout.splitlines(), strict=True):
        n, full, possible, *cols = map(int, row.split())
        check(0 <= possible <= full <= n and len(cols) == 15, "Wrong search counters")
        locations = {}
        for i, tag in enumerate(RULES):
            x0, x1, x2, priority, score = cols[5 * i : 5 * i + 5]
            if n == 0:
                check(
                    x0 == x1 == x2 == priority == score == -1, "Selection on empty grid"
                )
                continue
            check(0 <= x0 < x1 < x2 < len(pos), "Invalid choice")
            ix = (x0, x1, x2)
            p, q, r = map(int, pos[list(ix)])
            check(
                (min(q - p, r - q) >= 50) == (name == "spaced"),
                "Wrong distance category",
            )
            a, b = hist(x, ix), hist(y, ix)
            if tag == "center":
                check(
                    priority == 4096 - abs(p + 150) - abs(q) - abs(r - 150)
                    and score == 0,
                    "Distance mismatch",
                )
            else:
                check(score == rank(a, b)[0], "Score mismatch")
                check(
                    priority
                    == (
                        0
                        if tag == "peak"
                        else min(u + v for u, v in zip(a, b, strict=True))
                    ),
                    "Support mismatch",
                )
            locations[tag] = ix
        result[name] = (n, full, possible, locations)
    check(sum(z[0] for z in result.values()) == comb(len(pos), 3), "Partial search")
    return result


def oracle(pos, x, y):
    """Deliberately scalar reference on tiny inputs."""
    out = {b: Counter() for b in BANDS}
    candidates = {b: {} for b in BANDS}
    for ix in combinations(range(len(pos)), 3):
        i, j, k = (int(pos[t]) for t in ix)
        band = "spaced" if min(j - i, k - j) >= 50 else "nearby"
        a, b = hist(x, ix), hist(y, ix)
        least = min(u + v for u, v in zip(a, b, strict=True))
        n = out[band]
        n["total"] += 1
        n["full"] += int(least > 0)
        n["variable"] += int(
            any(
                all((a if m.bit_count() % 2 == bit else b)[m] for m in range(8))
                for bit in (0, 1)
            )
        )
        z, _ = rank(a, b)
        for label, values in zip(
            RULES,
            [(z,), (least, z), (-abs(i + 150) - abs(j) - abs(k - 150),)],
            strict=True,
        ):
            if label not in candidates[band] or values > candidates[band][label][0]:
                candidates[band][label] = (values, ix)
    return {
        b: (
            n["total"],
            n["full"],
            n["variable"],
            {k: v[1] for k, v in candidates[b].items()},
        )
        for b, n in out.items()
    }


def check_reference(exe):
    rng = np.random.default_rng(562090)
    for i in range(32):
        n = 3 + i % 14
        pos = np.sort(rng.choice(np.arange(-512, 512), n, replace=False))
        x, y = rng.integers(0, 2, size=(2, 16, n), dtype=np.int8)
        if i % 8 == 0:
            y = x.copy()
        if i % 8 == 1:
            x.fill(0)
        if i % 8 == 2:
            y = 1 - x
        if i % 8 == 3:
            pos = np.arange(n)
        if i % 8 == 4:
            pos = 50 * np.arange(n) - 400
        check(
            scan(exe, pos, x, y) == oracle(pos, x, y), "Disagreement with pilot oracle"
        )


if __name__ == "__main__":
    with binary() as path:
        check_reference(path)
    print(
        "Checked 32 small screens against a direct enumeration, including ties and empty bands."
    )
