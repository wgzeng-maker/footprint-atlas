"""Control for saturation and compute optimal two-rate calibration error."""

import argparse
from fractions import Fraction
from itertools import product
from statistics import mean

from activation.extract import require
from activation.tables import table
from footprint_atlas import dominance as order
from footprint_atlas import calibration
from .edges import TARGETS, VIEWS, add_masks, rate, improves, numeric, tv_upper
from . import RESULTS
from .reporters import METHODS, SAMPLES, TIMES, WIDTHS, read_edges, read_tf
from . import source


def losses(prediction, raw, baselines):
    lo, hi, cc = raw
    d = abs(prediction - cc)
    out = dict(low=lo, high=hi, resolved=cc, prediction=prediction, loss=d)
    for name, null in baselines.items():
        out[name] = null
        out["improve_" + name] = abs(null - cc) - d
        out["better_" + name] = int(improves(null, prediction, lo, hi))
        out["worse_" + name] = int(improves(prediction, null, lo, hi))
    return numeric(out)


def controls(prefix, pack, reference):
    out = []
    for k, (x, y, raw) in enumerate(pack, 1):
        checks = dict(tf=x, ceiling=Fraction(1), earlier=reference[k - 1])
        out.append(dict(**prefix, version=k, **losses(y, raw, checks)))
    (u, v, (lft, m, a)), (x, y, (g, h, b)) = pack
    contrast = (lft - h, m - g, a - b)
    row = losses(
        v - y,
        contrast,
        dict(tf=u - x, zero=Fraction(), earlier=reference[0] - reference[1]),
    )
    return out, dict(**prefix, **row)


def calibrate(p, q, norm, targets):
    """Each empirical comparison is allowed an independently fitted decoder."""
    most = calibration.optimistic(p, q, monotone=norm)
    reliable = calibration.Frontier(p[2], q[2], monotone=norm)
    delta = (
        order.bounds(q, p)[1].best()[1]
        if norm
        else tv_upper(p[2], q[2], sum(p[0].values()), sum(q[0].values()))
    )
    for key, (a, b) in targets.items():
        require(a >= b, "Higher target expected on background one")
        fit = most.fit(a, b)
        complete = reliable.fit(a, b)
        previous = max(Fraction(), (a - b - delta) / 2)
        require(
            previous <= fit.error <= (a - b) / 2 and complete.error <= (a - b) / 2,
            "Level bound inconsistent",
        )
        yield numeric(
            dict(
                target=key,
                first=a,
                second=b,
                difference_limit=delta,
                from_difference=previous,
                error=fit.error,
                extra_error=fit.error - previous,
                weight=fit.weight,
                support=fit.support,
                incompatible=int(fit.error > 0),
                cc_error=complete.error,
                cc_weight=complete.weight,
                cc_support=complete.support,
            )
        )


def run():
    tf = read_tf()
    joint = source.read()
    edges = {k: read_edges(k, (1, 2)) for k in VIEWS}
    levels = []
    contrasts = []
    fits = []
    for n, t in product(WIDTHS, TIMES):
        pilot = order.contrast(
            tf[n, t, 2, *SAMPLES[0]], tf[n, t, 1, *SAMPLES[0]]
        ).best()[0]
        rules = dict(any=order.Label(threshold=1), mean="mean", pilot=pilot)
        for method in METHODS:
            earlier = {}
            for s, r in SAMPLES:
                held = (s, r) != SAMPLES[0]
                tag = dict(
                    sites=n, minute=t, method=method, series=s, rep=r, held=int(held)
                )
                keys = [(n, t, k, s, r) for k in (1, 2)]
                raw = {name: [b[*k, method] for k in keys] for name, b in edges.items()}
                unions = [add_masks(joint[k], 1) for k in keys]
                targets = {}
                for target, rule in rules.items():
                    pack = []
                    for k, h, g in zip(keys, unions, raw["both"], strict=True):
                        pack.append(
                            (
                                rate(tf[k], rule, n),
                                rate(h, rule, n),
                                tuple(rate(v, rule, n) for v in g),
                            )
                        )
                    if not held:
                        earlier[target] = tuple(a[2][2] for a in pack)
                    else:
                        rows, row = controls(
                            dict(**tag, target=target), pack, earlier[target]
                        )
                        levels.extend(rows)
                        contrasts.append(row)
                    targets[target] = tuple(a[0] for a in pack)
                for view, (p, q) in raw.items():
                    for family in ("monotone", "arbitrary"):
                        for rec in calibrate(p, q, family == "monotone", targets):
                            fits.append(dict(**tag, view=view, family=family, **rec))
        print("Completed", n, "sites at", t, "minutes", flush=True)
    require(
        len(levels) == 288 and len(contrasts) == 144 and len(fits) == 1152,
        "Unexpected calibration inventory",
    )
    return dict(calibration=fits, levels=levels, changes=contrasts)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    results = run()
    for k, v in results.items():
        table(k, v, opts.write, RESULTS)
    for k in ("changes", "levels"):
        print(k, "mean error, then improvement over baseline in points", flush=True)
        for method, target in product(METHODS, TARGETS):
            block = [
                v for v in results[k] if v["method"] == method and v["target"] == target
            ]
            print(
                method,
                target,
                *(
                    f"{key} {100 * mean(r[key] for r in block):.2f}"
                    for key in block[0]
                    if key.startswith(("loss", "improve_"))
                ),
            )
    for view, family, target in product(VIEWS, ("monotone", "arbitrary"), TARGETS):
        block = [
            v
            for v in results["calibration"]
            if v["held"]
            and (v["view"], v["family"], v["target"]) == (view, family, target)
        ]
        all_pass = sum(
            all(v["incompatible"] for v in block if (v["sites"], v["minute"]) == (n, t))
            for n, t in product(WIDTHS, TIMES)
        )
        print(
            view,
            family,
            target,
            "incompatible",
            sum(v["incompatible"] for v in block),
            "of 48, repeated",
            all_pass,
            "of 8, mean floor",
            round(100 * mean(v["error"] for v in block), 2),
        )


if __name__ == "__main__":
    main()
