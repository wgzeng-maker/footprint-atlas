"""Is the downstream response concentrated in an existing footprint interval?"""

import argparse
import numpy as np
from itertools import product
from statistics import mean
from activation.extract import require
from activation.tables import table
from . import panel, controls, panel_reads, spike_source, spike_raw, model, costa
from .run import OUT
from expression import source

CENTER = np.array([3, 4, 5])
FLANKS = np.array([0, 1, 2, 6])
TAGS = ("center", "flanks", "local", "open", "protected", "conditional")
MODES = source.MODES + spike_raw.METHODS


def summarize(r):
    """Pattern scores and a joint table for the four flanking calls."""
    code, counts = controls.decode(r)
    n = counts.sum()
    require(n > 0, "No complete reads")
    bits = (code[:, None] & panel_reads.POWERS) != 0
    center = bits[:, CENTER].sum(axis=1)
    outside = bits[:, FLANKS].sum(axis=1)
    exposed = bits[:, 2] & bits[:, 6]
    protected = exposed & (center < 2)
    support = int(counts @ exposed)
    x = float((counts @ center) / (3 * n))
    y = float((counts @ outside) / (4 * n))
    k = bits[:, FLANKS] @ np.array([8, 4, 2, 1])
    size = np.bincount(k, weights=counts, minlength=16)
    marks = np.bincount(k, weights=counts * center, minlength=16)
    table = (
        size / n,
        np.divide(marks, 3 * size, where=size > 0, out=np.zeros_like(size)),
    )
    return dict(
        rows=int(n),
        center=x,
        flanks=y,
        local=x - y,
        open_n=support,
        open=float(support / n),
        protected=float((counts @ protected) / n),
        conditional=float((counts @ protected) / support) if support else None,
        match=table,
    )


def delta(four):
    result = dict(
        min_rows=min(r["rows"] for r in four), min_open=min(r["open_n"] for r in four)
    )
    a, b, c, d = four
    for name in TAGS:
        result[name] = (
            None
            if any(x[name] is None for x in four)
            else a[name] - b[name] - c[name] + d[name]
        )
    mass, effect = controls.standardize([r["match"] for r in four])
    result.update(overlap=mass, matched=effect)
    return result


def summarize_set(rows):
    n = min(r["min_rows"] for r in rows)
    m = min(r["min_open"] for r in rows)
    mass = min(r["overlap"] for r in rows)
    return dict(
        min_rows=n,
        min_open=m,
        overlap=mass,
        **{
            t: mean(r[t] for r in rows) if all(r[t] is not None for r in rows) else None
            for t in (*TAGS, "matched")
            if t not in ("conditional", "matched")
        },
        conditional=mean(r["conditional"] for r in rows) if m >= 100 else None,
        matched=mean(r["matched"] for r in rows) if mass >= 0.5 else None,
    )


def unsorted():
    libs = {x["run"]: x for x in panel.libraries()}
    data = {}
    for r in panel_reads.stored():
        lib = libs[r["run"]]
        bg, n = int(r["background"]), int(r["sites"])
        if (bg, n) in panel.expected(lib["group"]) and n in (0, *controls.HIGH):
            key = (
                lib["group"].removesuffix("_extra"),
                int(lib["rep"]),
                r["method"],
                bg,
                n,
            )
            data[key] = summarize(r)
    groups, decisions = [], []
    for c, rep, m, bg in product(model.ORDER, (1, 2), controls.RULES, range(3)):
        a, b = model.CONTRASTS[c]
        rows = {
            n: delta([data[g, rep, m, bg, t] for t in (n, 0) for g in (a, b)])
            for n in controls.HIGH
        }
        for subset in controls.TARGETS:
            use = [v for k, v in rows.items() if subset == "with7" or k != 7]
            groups.append(
                dict(
                    contrast=c,
                    rep=rep,
                    method=m,
                    background=bg,
                    subset=subset,
                    **summarize_set(use),
                )
            )
    for c, subset in product(model.ORDER, controls.TARGETS):
        x = [q for q in groups if (q["contrast"], q["subset"]) == (c, subset)]
        primary = [r for r in x if r["method"] == "gapped"]
        require(len(x) == 12 and len(primary) == 6, "Incomplete local panel")
        effects = [
            mean(r["local"] for r in x if r["method"] == m and r["rep"] == i)
            for m in controls.RULES
            for i in (1, 2)
        ]
        positive = sum(r["local"] > 0 for r in primary)
        ok = min(effects) > 0.02 and all(
            r["local"] > 0 and r["min_rows"] >= 100 for r in x
        )
        decisions.append(
            dict(
                contrast=c,
                subset=subset,
                **summarize_set(primary),
                rep1=effects[0],
                rep2=effects[1],
                positive=positive,
                passes=int(ok),
            )
        )
    return groups, decisions


def sorted_data(include_reads=True):
    data = {}
    for r in spike_source.stored():
        key = r["mode"], int(r["rep"]), int(r["dose"]), r["assay"], r["sort"]
        data[key] = summarize(r)
    if include_reads:
        libs = {r["run"]: r for r in costa.libraries()}
        for r in spike_raw.stored():
            lib = libs[r["run"]]
            k = (
                r["method"],
                int(lib["rep"]),
                int(lib["dose"]),
                r["assay"],
                r["group"].upper(),
            )
            require(r["group"] == lib["group"] and k not in data, "Repeated raw sample")
            item = summarize(r | dict(short_complete=r["kept"]))
            item["residual"] = int(r["residual_marks"]) / int(r["residual_calls"])
            require(
                abs(item["residual"] - float(r["residual"])) < 1e-10, "Non-target mean"
            )
            require(
                abs((item["center"] * 3 + item["flanks"] * 4) / 7 - float(r["down"]))
                < 1e-10,
                "D mean",
            )
            code, cnt = controls.decode(r | dict(short_complete=r["kept"]))
            profile = cnt @ ((code[:, None] & panel_reads.POWERS) > 0)
            require(np.array_equal(profile, model.array(r["profile"], 14)), "Profile")
            data[k] = item
    return data


def paired(data, modes=MODES):
    groups, score = [], []
    for m, rep, dose in product(modes, (1, 2), source.DOSES):
        four = [
            data[m, rep, dose, assay, sort]
            for assay in ("reporter", "spike")
            for sort in ("ON", "OFF")
        ]
        d = delta(four)
        a, b, c, e = four

        def down(z):
            return (3 * z["center"] + 4 * z["flanks"]) / 7

        groups.append(
            dict(
                method=m,
                rep=rep,
                dose=dose,
                reporter=down(a) - down(b),
                spike=down(c) - down(e),
                down=down(a) - down(b) - down(c) + down(e),
                control=a["residual"] - b["residual"] - c["residual"] + e["residual"]
                if "residual" in a
                else None,
                **d,
            )
        )
    for m in modes:
        x = [r for r in groups if r["method"] == m]
        require(len(x) == 8, "Incomplete expression comparisons")
        score.append(
            dict(
                method=m,
                **summarize_set(x),
                **{t: mean(r[t] for r in x) for t in ("reporter", "spike", "down")},
                control=mean(r["control"] for r in x)
                if x[0]["control"] is not None
                else None,
                low=mean(r["down"] for r in x if r["dose"] == 2),
                positive=sum(r["local"] > 0 for r in x),
                down_positive=sum(r["down"] > 0 for r in x),
            )
        )
    return groups, score


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    a, b = unsorted()
    c, d = paired(sorted_data())
    for name, rows in (
        ("local_groups", a),
        ("local_panel", b),
        ("local_pairs", c),
        ("local_sorted", d),
    ):
        table(name, rows, args.write, directory=OUT)
    print(
        "After control subtraction. Positive means more marking in the three central positions relative to their neighbors."
    )
    for x in [q for q in b if q["subset"] == "with7"] + d:
        print(
            f"{x.get('contrast', x.get('method')):<12} {x['local'] * 100:+6.2f} points"
        )


if __name__ == "__main__":
    main()
