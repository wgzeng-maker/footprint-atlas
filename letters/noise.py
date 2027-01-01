"""Simultaneous, one-sided simulation-noise checks on the frozen pairs. See NOISE_PLAN.md."""

from collections import Counter
from math import comb, prod
import argparse

from hidden.audit import unpack
from triage.direct import extras
from patches.tables import require, data, emit

from .recount import OUT

WEIGHTS = (1, 2, 4, 8, 16, 24, 28, 32)


def mt(hist, b, p):
    """Numerator and denominator of the mixture e-value for mean p/100."""
    q = 32 * (100 + p) * b
    require(
        -100 < p <= 100
        and b > 0
        and all(abs(k) <= b and n >= 0 for k, n in hist.items()),
        "Invalid score",
    )
    top = sum(
        prod((q + t * (100 * k - p * b)) ** n for k, n in hist.items()) for t in WEIGHTS
    )
    return top, len(WEIGHTS) * q ** sum(hist.values())


def lower(scores, b, m):
    require(
        len(scores) > 0 and len(scores) % b == 0 and m >= 1, "Empty or incomplete trial"
    )
    hist = Counter(sum(scores[i : i + b]) for i in range(0, len(scores), b))
    lo, hi = -100, 100
    while hi > lo + 1:
        p = (lo + hi) // 2
        n, d = mt(hist, b, p)
        if n >= 20 * m * d:
            lo = p
        else:
            hi = p
    return lo


def deltas(x, y, i, j, sign, start, n):
    a = x[i] ^ x[j]
    b = y[i] ^ y[j]
    # Discordance in the first minus discordance in the second.
    return [sign * (((a >> k) & 1) - ((b >> k) & 1)) for k in range(start, start + n)]


def tests(rows, raw, more, reserve):
    m = len(rows)
    pool = 2 * sum(int(r["pairs"]) * comb(int(r["versions"]) - 1, 2) for r in rows)
    require(m == 195 and pool == 1882780, "Wrong family sizes")
    for r, s in zip(rows, reserve, strict=True):
        w, x, y = r["window"], r["first"], r["other"]
        i, j = int(r["left"]), int(r["right"])
        sign = 1 if int(r["pilot"]) >= 0 else -1
        z = deltas(raw[w][x], raw[w][y], i, j, sign, 64, 128)
        require(
            sum(z[:64]) == sign * int(r["second"])
            and sum(z[64:]) == sign * int(r["third"]),
            "Different contrast",
        )
        runs = [("checks", z)]
        require(
            all(
                s[k] == r[k]
                for k in ("window", "site", "first", "other", "left", "right")
            ),
            "Misordered additional results",
        )
        n = int(s["matched"])
        if n:
            a, b = more[w, x], more[w, y]
            require(n == min(a[0], b[0]), "Unmatched length")
            later = deltas(a[1], b[1], i, j, sign, 0, n)
            for k, h in enumerate((later[: n // 2], later[n // 2 :]), 1):
                require(
                    sum(h)
                    == sign
                    * (int(s["other_half" + str(k)]) - int(s["first_half" + str(k)])),
                    "Additional changes differ",
                )
            runs.extend([("combined", z + later), ("extra", later)])
        for name, seq in runs:
            row = {
                k: r[k]
                for k in (
                    "window",
                    "site",
                    "first",
                    "other",
                    "left",
                    "right",
                    "nominated",
                    "repeated",
                )
            }
            row.update(
                direction=sign,
                stage=name,
                n=len(seq),
                gain=seq.count(1),
                loss=seq.count(-1),
                net=sum(seq),
            )
            for b, label in [(1, "row"), (16, "block")]:
                for size, kind in [(m, "pilot"), (pool, "all")]:
                    row[label + "_" + kind] = lower(seq, b, size)
            yield row


def run(write=False):
    raw = unpack()
    rows = list(
        tests(data(OUT / "positions.csv"), raw, extras(raw), data(OUT / "reserve.csv"))
    )
    emit("noise.csv", rows, write, OUT)
    for part in ("checks", "combined", "extra"):
        a = [r for r in rows if r["stage"] == part]
        print(
            part,
            len(a),
            {
                k: (sum(r[k] >= 0 for r in a), sum(r[k] >= 10 for r in a))
                for k in ("row_pilot", "row_all", "block_pilot", "block_all")
            },
        )
        for s in sorted(a, key=lambda r: -r["row_pilot"])[:4]:
            print(
                *(
                    s[k]
                    for k in (
                        "window",
                        "site",
                        "first",
                        "other",
                        "direction",
                        "n",
                        "gain",
                        "loss",
                        "net",
                        "row_pilot",
                        "row_all",
                        "block_pilot",
                        "block_all",
                    )
                )
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
