"""Rebuild the map from 790 archived, simulated edits and measured originals."""

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path

from footprint_atlas import changes, store, thresholds, web
from patches.tables import emit, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def scan():
    from footprint_atlas import design, data, shift_scan

    cfg = design.Settings()
    rows = [
        changes.entry(shift_scan.archive(w, k, cfg))
        for w in data.checked(data.files("archive"), cfg.mode)
        for k in sorted(w.edits)
    ]
    require(
        len(rows) == 790 and sum(r["pairs"] for r in rows) == 2766818, "Mouse panel"
    )
    return dict(
        format="footprint-atlas/changes/1",
        guard=cfg.guard,
        points=cfg.pair_points,
        rows=rows,
    )


def read():
    body = gzip.decompress((OUT / "mouse.json.gz").read_bytes())
    doc = json.loads(body)
    require(
        doc["format"] == "footprint-atlas/changes/1"
        and body.decode() == store.encode(doc),
        "Wrong document",
    )
    return doc


def predictions(doc):
    rows = [r for r in doc["rows"] if len(r["changes"]) == 1]
    for k in changes.MODES:
        choices = [r for r in rows if "left" in r[k]]
        groups = dict(selected=choices)
        if k == "within":
            groups["linked"] = [r for r in choices if changes.keep(r, k)]
            groups["both"] = [r for r in choices if r[k]["grade"] == "both"]
        else:
            groups["repeated"] = [r for r in choices if changes.keep(r, k)]
        for subset, z in groups.items():

            def right(r):
                a, b, c = changes.metric(r[k])
                return (
                    a["within"] is not None
                    and min(g["right"] * (1 if a["within"] > 0 else -1) for g in (b, c))
                    >= doc["points"] / 100
                )

            h = [r[k] for r in z]
            v = [changes.metric(t) for t in h]
            m = [
                min(abs(a[1]["exception"]), abs(a[2]["exception"]))
                if item["same_sign"]
                else 0
                for item, a in zip(h, v, strict=True)
            ]
            readable = [changes.coverage(s["original"]) for s in h]
            yield dict(
                metric=k,
                subset=subset,
                edits=len(z),
                pairs=len(changes.groups(z, k)),
                windows=len({r["window"] for r in z}),
                right_alone=sum(right(r) for r in z) if k == "within" else None,
                neither=sum(a[1]["exception"] == a[2]["exception"] == 0 for a in v),
                either=sum(any(b["exception"] for b in a[1:]) for a in v),
                both=sum(item["exception_twice"] for item in h),
                all_three=sum(item["same_sign"] for item in h),
                crossed=sum(item["crossed"] for item in h),
                five=sum(q >= 0.05 for q in m),
                ten=sum(q >= 0.10 for q in m),
                coverage=sum(s["readable"] > 0 for s in readable),
                sparse=sum(s["members"] < 5 for s in readable),
            )


def deeper(doc):
    from recheck import audit, extra

    raw = audit.decode()
    more = extra.load(raw)
    for r in doc["rows"]:
        if len(r["changes"]) != 1:
            continue
        w, k = r["edit"].split("-")
        if (w, k) not in more:
            continue
        n = more[w, k][0]
        require(n <= more[w, "WT"][0], "Not enough reference draws")
        for mode in changes.MODES:
            h = r[mode]
            if "left" not in h:
                continue
            x, y = (
                extra.histogram(more[w, key][1], h["left"], h["right"], 0, n)
                for key in ("WT", k)
            )
            q = thresholds.bounds(x, y).forced
            pilot = changes.metric(h)[0]["exception"]
            yield dict(
                edit=r["edit"],
                metric=mode,
                left=h["left"],
                right=h["right"],
                grade=h["grade"],
                n=n,
                wt="|".join(map(str, x)),
                alt="|".join(map(str, y)),
                exception=str(q),
                same_pilot=int(q * pilot > 0),
                same_three=int(q * pilot > 0 and h["same_sign"]),
            )


def export(doc, write):
    for p, body in {
        "explore.html": web.render(store.encode(doc), "changes"),
        "network.graphml": changes.graph(doc),
    }.items():
        fname = ROOT / p
        if write:
            fname.write_bytes(body.encode())
        else:
            require(fname.read_bytes() == body.encode(), p + " differs")
        print(p, len(body.encode()), "bytes")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--from-counts", action="store_true")
    p.add_argument("--no-html", action="store_true")
    a = p.parse_args()
    if a.from_counts:
        doc = read()
    else:
        doc = scan()
        if a.write:
            OUT.mkdir(parents=True, exist_ok=True)
            (OUT / "mouse.json.gz").write_bytes(
                gzip.compress(store.encode(doc).encode(), mtime=0)
            )
        require(doc == read(), "Count mismatch")
    emit("edits.csv.gz", changes.records(doc), a.write, OUT)
    emit("overview.csv", predictions(doc), a.write, OUT)
    follow = list(deeper(doc))
    emit("extra.csv", follow, a.write, OUT)
    for k in changes.MODES:
        rows = [r for r in follow if r["metric"] == k]
        print(
            k, len(rows), "extra", Counter(r["grade"] for r in rows if r["same_pilot"])
        )
    if not a.no_html:
        export(doc, a.write)
    changes.show(doc)


if __name__ == "__main__":
    main()
