"""Follow-up checks on the size and positional specificity of profile predictions."""

import argparse
from pathlib import Path

import numpy as np

from allocation import profile
from benchmark import write
from forecast import D
from panel import panel, logits
from sources import require, cache_root

REPEATS = 19999
NAMES = (
    "accuracy",
    "constant_accuracy",
    "accuracy_gain",
    "log_gain",
    "log_vs_constant",
    "residual_alignment",
    "residual_gain",
    "full_gain",
)


def explicit(calls, version, logits, target):
    """Directly enumerate read pairs, independently of the count shortcut."""
    a = calls[version == 0][:, target]
    b = calls[version == 1][:, target]
    pos = logits[0, target] - logits[1, target]
    delta = a[:, None, :] - b[None, :, :]
    ok = (a[:, None, :] >= 0) & (b[None, :, :] >= 0) & (delta != 0)
    sign = delta[ok]
    n = len(sign)
    require(n > 0, "No discordance")
    paired = sign * np.broadcast_to(pos, ok.shape)[ok]
    constant = sign * pos.mean()
    acc = np.mean(0.5 + 0.5 * np.sign(paired))
    fixed = np.mean(0.5 + 0.5 * np.sign(constant))
    logp = -np.logaddexp(0, -paired).mean()
    diff = logp + np.logaddexp(0, -constant).mean()
    archived = profile(calls, version, logits, target)
    require(
        n == archived["discordances"]
        and abs(logp + np.log(2) - archived["site_gain"]) < 1e-10
        and abs(diff - archived["site_vs_constant"]) < 1e-10,
        "Read pairs do not reproduce the site score",
    )
    return dict(
        accuracy=acc,
        constant_accuracy=fixed,
        accuracy_gain=acc - fixed,
        log_gain=logp + np.log(2),
        log_vs_constant=diff,
    )


def outside_simple(dna, profile, pos):
    """Residualize by fixed coordinates and the average model profile only."""
    probabilities = np.exp(-np.logaddexp(0.0, -profile[:, pos]))
    shift = probabilities[0] - probabilities[1]
    base = probabilities.mean(axis=0)
    bins = D[pos] // 64
    groups = np.unique(bins)
    is_a = np.array([dna[j + 512] == "A" for j in pos])
    mat = np.column_stack(
        [np.ones(len(pos)), bins[:, None] == groups[None, 1:], is_a, base, base**2]
    )
    fit, _, rank, _ = np.linalg.lstsq(mat, shift, rcond=None)
    residual = shift - mat @ fit
    require(np.max(abs(mat.T @ residual)) < 1e-9, "Projection failed")
    return shift, residual, int(rank)


def evaluate(item, profiles, rng, n):
    c, v = item["calls"], item["version"]
    dna = item["seqs"][0]
    sites = np.array([x in "AT" for x in dna[512:1536]])
    row = explicit(c, v, profiles, sites & (D > 10))
    row.update(
        {"far_" + k: z for k, z in explicit(c, v, profiles, sites & (D > 32)).items()}
    )
    pos = np.flatnonzero((c >= 0).all(axis=0) & (D > 32))
    shift, r, rank = outside_simple(dna, profiles, pos)
    m = c[:, pos]
    d = m[v == 0].mean(axis=0) - m[v == 1].mean(axis=0)
    gain = np.mean(2 * r * d - r * r)
    improvement = np.mean((d - (shift - r)) ** 2 - (d - shift) ** 2)
    require(abs(gain - improvement) < 1e-12, "Not a nested comparison")
    # All permutations reassign the same per-read projection. Since the
    # contrast is linear, no full shuffled profile needs to be materialized.
    scalar = m @ r / len(r)
    weights = np.where(v == 0, 1 / (v == 0).sum(), -1 / (v == 1).sum())
    stat = weights @ scalar
    require(abs(stat - np.mean(r * d)) < 1e-12, "Wrong read contribution")
    null = np.zeros(n)
    for orient in (0, 1):
        ix = item["rev"] == orient
        null += rng.permuted(np.tile(weights[ix], (n, 1)), axis=1) @ scalar[ix]
    row.update(
        sites=len(pos),
        rank=rank,
        residual_alignment=stat,
        residual_gain=gain,
        full_gain=np.mean(2 * shift * d - shift**2),
    )
    return row, null


def summarize(rows):
    out = []
    names = [*NAMES, *("far_" + k for k in NAMES[:5])]
    for key in ["all", "perfect", "omit_chr1", "omit_chr3", "omit_chr6"]:
        group = [
            r
            for r in rows
            if key == "all"
            or (key == "perfect" and r["perfect"])
            or (key.startswith("omit_") and not r["region"].startswith(key[-1] + "-"))
        ]
        x = np.array([[r[n] for n in names] for r in group])
        b = np.random.default_rng(4317).integers(len(x), size=(10000, len(x)))
        lo, hi = np.quantile(x[b].mean(axis=1), [0.025, 0.975], axis=0)
        for i, k in enumerate(names):
            out.append(
                dict(
                    setting=key,
                    metric=k,
                    regions=len(x),
                    mean=x[:, i].mean(),
                    lower=lo[i],
                    upper=hi[i],
                )
            )
    return out


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(7411)
    rows = []
    null = []
    for key, stats, item in panel(d, False):
        if not stats["pass"]:
            continue
        row, sim = evaluate(item, logits(d, key, item)[0], rng, REPEATS)
        rows.append(dict(region=key, perfect=int(stats["min_agreement"] == 1), **row))
        null.append(sim)
    require(len(rows) == 44, "Panel changed")
    actual = np.mean([r["residual_alignment"] for r in rows])
    sims = np.mean(null, axis=0)
    p = (1 + np.sum(sims >= actual - 1e-14)) / (REPEATS + 1)
    write(dest / "specificity.csv", summarize(rows))
    write(dest / "specificity_regions.csv", rows)
    write(
        dest / "specificity_null.csv",
        [dict(actual=actual, shuffled=sims.mean(), repeats=REPEATS, p=p)],
    )
    print("Explicit pairs agree. Residual permutation probability", p)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
