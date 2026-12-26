"""Keep one substitution per window. Assess only on separate model output."""

import argparse
from collections import defaultdict
import numpy as np
from activation.tables import table
from footprint_atlas import effects, data
from footprint_atlas.core import check, scan
from footprint_atlas.design import Settings, grid
from pairing import study
from . import compare, concentration

METHODS = (
    "sites",
    "mean",
    "agreement",
    "peak_d",
    "mean_d",
    "square_d",
    "motif",
    "loss",
)
REFERENCES = ("sites", "motif", "loss")


def score(x, y, p, ann):
    ij = np.triu_indices(len(p), 1)
    mask = p[ij[1]] - p[ij[0]] >= compare.NEAR
    ij = ij[0][mask], ij[1][mask]
    site = scan(x, y, ij)
    d = effects.section(x, y, ij).d
    return dict(
        sites=float(abs(site.profile).mean() / 64),
        mean=abs(float(site.profile.mean() / 64)),
        agreement=float(max(abs(site.same)) / 64),
        peak_d=int(abs(d).max()),
        mean_d=float(abs(d).mean()),
        square_d=float((d * d).mean()),
        motif=int(ann["prior"] or 0),
        loss=float(ann["wt_bits"] or 0) - float(ann["edit_bits"] or 0),
    )


def pilot():
    ann = concentration.annotations()
    rows = []
    for w in data.files("archive"):
        if w.name.startswith("W"):
            for tag, changes in sorted(w.edits.items()):
                if len(changes) != 1:
                    continue
                cg = grid(w, tag, Settings())
                check(not cg.blocked, "Changed readouts")
                x, y = cg.rows(w, tag, slice(64))
                rows.append(
                    dict(
                        window=w.name,
                        edit=w.key(tag),
                        scored=int(ann[w.key(tag)]["motif_status"] == "scored"),
                        **score(x, y, cg.retained, ann[w.key(tag)]),
                    )
                )
    check(len(rows) == 303 and sum(r["scored"] for r in rows) == 299, "Pilot count")
    return rows


def pick(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r["window"]].append(r)
    for w, group in sorted(groups.items()):
        for k in METHODS:
            ranked = sorted(group, key=lambda t: (-t[k], t["edit"]))
            chosen = ranked[0]
            yield dict(
                window=w,
                method=k,
                edit=chosen["edit"],
                options=len(group),
                tied=sum(v[k] == chosen[k] for v in group),
                selected_score=float(chosen[k]),
            )


def arrays(choices, measured):
    records = {r["edit"]: r for r in measured}
    groups = defaultdict(list)
    for r in measured:
        groups[r["window"]].append(r)
    n = sorted(groups)
    c = np.array([groups[w][0]["chrom"] for w in n])
    num = np.array([len(groups[w]) for w in n])
    stack = {k: {r["window"]: r for r in choices if r["method"] == k} for k in METHODS}
    scores = {}
    checks = {}
    for method in ("uniform", *METHODS):
        if method == "uniform":
            data = [
                [np.mean([r[x] for r in groups[w]]) for w in n]
                for x in ("signal", "weight")
            ]
            checks[method] = (None, None)
        else:
            winners = [stack[method][w] for w in n]
            chosen = [records[r["edit"]] for r in winners]
            check([r["window"] for r in chosen] == n, "Assignment")
            data = [[r[x] for r in chosen] for x in ("signal", "weight")]
            checks[method] = (
                sum(r["tied"] > 1 for r in winners),
                sum(r["edit"] == stack["sites"][r["window"]]["edit"] for r in winners),
            )
        scores[method] = np.array(data)
    check(min(num) >= 2 and (num.sum() == 303 and len(n) == 100), "Pilot panel")
    return c, num, scores, checks


def describe(scores, checks, num):
    grand = scores["uniform"][0].sum()
    for method, (a, b) in scores.items():
        tied, same = checks[method]
        yield dict(
            method=method,
            tied=tied,
            same=same,
            numerator=float(a.mean()),
            weight=float(b.mean()),
            squared=float(a.sum() / b.sum() * 1e4),
            positive=int((a > 0).sum()),
            share=float(np.sum(a / num) / grand),
        )


def examine(scores, c):
    draws = study.stratified(c)

    def values(values):
        a, b = values

        # First two columns are signal ratio and mean unnormalized numerator.
        def ratio(aa, bb, n):
            return np.stack([aa / bb * 1e4, aa / n], axis=-1)

        def subset(ix):
            return ratio(
                a[ix].sum(-1),
                b[ix].sum(-1),
                np.asarray(ix).sum() if ix.dtype == bool else ix.shape[-1],
            )

        check(np.all(b > 0), "No informative pairs")
        return dict(
            overall=ratio(a.sum(), b.sum(), len(a)),
            omitted=ratio(a.sum() - a, b.sum() - b, len(a) - 1),
            sampled=subset(draws),
            **{name: subset(c == name) for name in study.CHROMS},
        )

    all_values = {m: values(t) for m, t in scores.items()}
    for m, x in all_values.items():
        for ref in REFERENCES:
            if ref == m:
                continue
            diff = {k: v - all_values[ref][k] for k, v in x.items()}
            for j, key in enumerate(("squared", "numerator")):
                lo, hi = np.quantile(diff["sampled"][:, j], [0.025, 0.975])
                parts = {chrom: float(diff[chrom][j]) for chrom in study.CHROMS}
                loo = diff["omitted"][:, j]
                yield dict(
                    method=m,
                    against=ref,
                    estimate=key,
                    difference=float(diff["overall"][j]),
                    low=float(lo),
                    high=float(hi),
                    **parts,
                    leave_low=float(loo.min()),
                    leave_high=float(loo.max()),
                    passes=int(lo > 0 and min(parts.values()) > 0 and loo.min() > 0),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    scores = pilot()
    choices = list(pick(scores))
    c, num, stats, checks = arrays(choices, concentration.primary())
    summary = list(describe(stats, checks, num))
    tests = list(examine(stats, c))
    for key, rows in (
        ("pilot", scores),
        ("kept", choices),
        ("screen", summary),
        ("differences", tests),
    ):
        table(key, rows, args.write, directory=compare.OUT)
    for r in summary:
        print(
            r["method"], r["tied"], r["same"], "%.3f %.3f" % (r["squared"], r["share"])
        )


if __name__ == "__main__":
    main()
