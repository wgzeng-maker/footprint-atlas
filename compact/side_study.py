"""Recheck the nominated middle positions on measured originals and later predictions."""

from collections import Counter
import argparse

from footprint_atlas import sides
from letters.noise import lower
from triage.direct import extras, unpack
from triage.flags import emit, require
from .study import OUT
from .terminal import read


def votes(bits, coords, direction, n):
    i, j, k = coords
    left = bits[i] ^ bits[j]
    right = bits[j] ^ bits[k]
    # Difference in discordance in the opposite order.
    return [direction * (((right >> t) & 1) - ((left >> t) & 1)) for t in range(n)]


def bound(interval, d):
    return interval[0] if d > 0 else -interval[1]


def half(v, d):
    n = v["n"]
    return dict(
        n=n,
        **dict(zip(sides.LABELS, v["cells"], strict=True)),
        lead=v["score"],
        lower_sites=v["sites"][0][0],
        upper_sites=v["sites"][0][1],
        lower_outer=v["outer"][0][0],
        upper_outer=v["outer"][0][1],
        share=v["rate"] if v["rate"] is not None else "",
        under_product=v["product"],
        signed=d * v["score"],
    )


def summary(rows, check, method, group):
    winners = [r for r in rows if r["picked"]]
    extra = [r for r in winners if r["extra"]]
    both = [r for r in extra if r["ten"]]
    q = dict(
        group=group,
        method=method,
        edits=len(rows),
        trios=sum(r["tested"] for r in rows),
        qualifying=sum(r["hits"] for r in winners),
        picked=len(winners),
        regions=len({r["edit"][:3] for r in winners}),
        available=sum(r["extra"] for r in rows),
        checked=len(extra),
        prefix=sum(r["prefix"] for r in winners),
        prefix_extra=sum(r["prefix"] for r in extra),
        sign=sum(r["sign"] for r in extra),
        pooled=sum(r["pooled"] for r in extra),
        both=len(both),
        distinct=len(
            {(r["edit"][:3], r["left"], r["middle"], r["right"]) for r in both}
        ),
        prefix_both=sum(r["prefix"] for r in both),
    )
    for key, values in (("picked", winners), ("both", both)):
        for field in (
            "observed",
            "forced",
            "forced_cutoff",
            "opposite",
            "opposite_forced",
            "tied",
            "empty",
        ):
            q[key + "_" + field] = sum(r[field] for r in values)
    for field in (
        "site_sign",
        "site_ten",
        "outer_sign",
        "outer_ten",
        "product_sign",
        "product_ten",
    ):
        q[field] = sum(r[field] for r in both)
    for kind in ("row", "block", "row_all", "block_all"):
        for level in (0, 10):
            q[kind + str(level)] = (
                sum(check[r["edit"]][kind] >= level for r in extra)
                if method == "pairs"
                else ""
            )
    return q


def run(doc, write=False):
    raw = unpack()
    pool = extras(raw)
    details = []
    evidence = []
    measured = []
    checked = {}
    family = 2 * sum(len(w["edits"]) for w in doc["windows"])
    full = 4 * sum(r["sides"]["tested"] for w in doc["windows"] for r in w["edits"])
    require(family == 1484 and full == 4 * 88405415, "Family sizes")
    for w in doc["windows"]:
        key = w["name"]
        for r in w["edits"]:
            z = r["sides"]
            for mode, _ in sides.NAMES:
                name = r["edit"]
                row = dict(
                    edit=name,
                    method=mode,
                    tested=z["tested"],
                    picked=int(mode in z),
                    extra=int("extra" in r),
                )
                details.append(row)
                if mode not in z:
                    continue
                item = z[mode]
                p = item["sites"]
                orient = item["direction"]
                ds = (-orient, orient)
                row.update(
                    left=p[0],
                    middle=p[1],
                    right=p[2],
                    hits=item["hits"],
                    sign_edit=orient,
                    margin=item["margin"],
                    scale=item["scale"],
                )
                stages = sides.estimates(w, r, p)
                tags = ("WT", r["version"])
                x, y = [
                    sum(votes(raw[key][t], p, d, 64))
                    for t, d in zip(tags, ds, strict=True)
                ]
                row.update(early_wt=x, early_alt=y, prefix=int(min(x, y) >= 7))
                info = sides.observed(w, p)
                require(info and info["n"] == w["measured"], "Observation lost")
                _, a, b, _ = info["cells"]
                advantage = ds[0] * (a - b)
                low = bound(info["score"], ds[0])
                high = -bound(info["score"], ds[1])
                q = info["conditional"]
                measured.append(
                    dict(
                        edit=name,
                        method=mode,
                        left=p[0],
                        middle=p[1],
                        right=p[2],
                        expected=ds[0],
                        n=info["n"],
                        complete=info["complete"],
                        match_left=a,
                        match_right=b,
                        possible_empty=int(info["empty"]),
                        minimum=q[0] if q[0] is not None else "",
                        maximum=q[1] if q[1] is not None else "",
                        lead=advantage,
                        low=low,
                        high=high,
                    )
                )
                row.update(
                    observed=int(advantage > 0),
                    forced=int(low > 0),
                    forced_cutoff=int(10 * low >= info["n"]),
                    opposite=int(advantage < 0),
                    opposite_forced=int(high < 0),
                    tied=int(advantage == 0 and a + b > 0),
                    empty=int(a + b == 0),
                )
                for b, g in stages.items():
                    for d, v, role in zip(ds, g, ("original", "edited"), strict=True):
                        evidence.append(
                            dict(
                                edit=name,
                                method=mode,
                                stage=b.replace(" ", ""),
                                version=role,
                                **half(v, d),
                            )
                        )
                actual = [
                    (d, v)
                    for k in ("First", "Second")
                    for d, v in zip(ds, stages[k], strict=True)
                ]
                metric = min(
                    d * v["score"] if mode == "pairs" else d * v["product"] * 4096
                    for d, v in actual
                )
                require(metric == item["margin"], "Picked margin")
                if not row["extra"]:
                    continue
                extra = [
                    (d, v)
                    for k in ("Half 1", "Half 2")
                    for d, v in zip(ds, stages[k], strict=True)
                ]
                row.update(
                    sign=int(all(d * v["score"] > 0 for d, v in extra)),
                    pooled=int(
                        all(
                            d * v["score"] > 0
                            for d, v in zip(ds, stages["Pooled"], strict=True)
                        )
                    ),
                    ten=int(sides.checked(stages, orient, 10)),
                )
                require(row["ten"] == item["repeat"], "Trio viewer classification")
                for col, k in [
                    ("site", "sites"),
                    ("outer", "outer"),
                    ("product", "product"),
                ]:
                    vals = [
                        v[k] * v["n"] * d if col == "product" else bound(v[k][0], d)
                        for d, v in extra
                    ]
                    row[col + "_sign"] = int(min(vals) > 0)
                    row[col + "_ten"] = int(min(vals) * 10 >= extra[0][1]["n"])
                if mode != "pairs":
                    continue
                n = stages["Pooled"][0]["n"]
                scores = [
                    votes(pool[key, t][1], p, d, n)
                    for t, d in zip(tags, ds, strict=True)
                ]
                for v, d, s in zip(stages["Pooled"], ds, scores, strict=True):
                    require(d * v["score"] == sum(s), "Recounted margin")
                check = checked[name] = dict(
                    edit=name,
                    n=n,
                    wt=sum(scores[0]),
                    edited=sum(scores[1]),
                    ten=row["ten"],
                )
                for col, b in [("row", 1), ("block", 16)]:
                    for suffix, m in [("", family), ("_all", full)]:
                        check[col + suffix] = min(lower(s, b, m) for s in scores)
    fields = list(max(details, key=len))
    for r in details:
        require(not (r.keys() - set(fields)), "Unexpected row schema")
    details = [{k: r.get(k, "") for k in fields} for r in details]
    summaries = []
    for prefix in ("R", "W"):
        for mode, _ in sides.NAMES:
            q = summary(
                [
                    r
                    for r in details
                    if r["method"] == mode and r["edit"].startswith(prefix)
                ],
                checked,
                mode,
                prefix,
            )
            summaries.append(q)
    for k, values in [
        ("choices", details),
        ("originals", measured),
        ("counts", evidence),
        ("noise", list(checked.values())),
        ("summary", summaries),
    ]:
        emit(
            "side_" + k + (".csv.gz" if k in ("choices", "counts") else ".csv"),
            values,
            write,
            OUT,
        )
    print(
        "Repeated paired nominations",
        dict(
            Counter(
                r["edit"][:3] for r in details if r["ten"] and r["method"] == "pairs"
            )
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(read(), p.parse_args().write)
