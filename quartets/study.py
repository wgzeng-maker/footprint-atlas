"""Scan archived matrices for four-row rearrangements preserving all pair tables."""

import argparse
from collections import Counter, defaultdict
import csv
import io
from pathlib import Path

from association.terminal import inputs
from shapes.terminal import read as study_table
from footprint_atlas import quartets as q

OUT = Path(__file__).resolve().with_name("results")
TALLIES = ("sets", "balanced", "far", "both")


def number(rows, key):
    return sum(r[key] > 0 for r in rows)


def matrix(samples, observed, name, tag, sites):
    if tag == "observed":
        columns = [observed[name][i] for i in sites]
        return [q.encode([x - 1 for x in row]) for row in zip(*columns, strict=True)]
    cols = [samples[name][tag][j] >> 64 for j in sites]
    return [sum(((x >> i) & 1) << k for k, x in enumerate(cols)) for i in range(128)]


def coordinates(versions):
    tags = [k for k in versions if k != "WT" and "+" not in k]
    edits = [int(t[1:-1]) for t in tags]
    return [i for i in versions["WT"] if min(abs(i - j) for j in edits) > 5]


def source():
    windows, measured = inputs()
    selected = defaultdict(dict)
    for r in study_table("nominated"):
        selected[r["window"]][r["edit"]] = r
    for name in sorted(windows):
        sites = coordinates(windows[name])
        chosen = selected[name]
        if any(
            len(sites) * (len(sites) - 1) != int(t["ordered"]) for t in chosen.values()
        ):
            raise ValueError("Wrong retained grid")
        yield name, sites, chosen, windows, measured


def anchor(t, sites):
    if not int(t["qualified"]):
        return None
    return sites.index(int(t["x"])), sites.index(int(t["y"]))


def records(kind, name, tag, sites, rows, taken):
    def hist(x):
        return "|".join(map(str, x))

    cert = taken["certificate"]
    return dict(
        source=kind,
        window=name,
        tag=tag,
        sites=len(sites),
        rows=len(rows),
        types=len(set(rows)),
        **{k: taken[k] for k in TALLIES},
        x=cert["x"] if cert else None,
        y=cert["y"] if cert else None,
        z=cert["z"] if cert else None,
        separation=cert["spacing"] if cert else None,
        complete=cert["complete"] if cert else None,
        flip=hist(cert["flip"]) if cert else None,
        actual=hist(cert["original"]) if cert else None,
        alternative=hist(cert["alternative"]) if cert else None,
    )


def response(rows, p, three, oriented):
    h = q.histogram(rows, p, three)
    i = 2 * oriented
    return h[i] + h[i + 1], h[i + 1]


def study():
    whole = []
    linked = []
    for name, sites, chosen, draws, measured in source():
        anchors = [anchor(t, sites) for t in chosen.values() if int(t["qualified"])]
        refs = {}
        raw = {}
        for role, tag in (("measured", "observed"), ("original", "WT")):
            rows = matrix(draws, measured, name, tag, sites)
            raw[role] = rows
            refs[role] = q.audit(rows, sites, anchors)
            whole.append(records(role, name, tag, sites, rows, refs[role][None]))
        for tag, t in sorted(chosen.items()):
            pair = anchor(t, sites)
            rows = matrix(draws, measured, name, tag, sites)
            obj = q.audit(rows, sites, [pair] if pair is not None else [])
            allrow = records("edited", name, tag, sites, rows, obj[None])
            whole.append(allrow)
            fields = {
                key: None for key in ("n", "pos", "wb", "wp", "mb", "mp", "rearranged")
            }
            if pair is None:
                counts = {k: 0 for k in TALLIES}
                counts["certificate"] = None
                context = {k: None for k in ("original_sets", "measured_sets")}
            else:
                counts = obj[pair]
                context = {k + "_sets": r[pair]["sets"] for k, r in refs.items()}
                if counts["certificate"]:
                    c = counts["certificate"]
                    three = (*pair, sites.index(c["z"]))
                    orient = 2 * int(t["x_event"]) + int(t["y_event"])
                    n, p = response(rows, len(sites), three, orient)
                    wb, wp = response(raw["original"], len(sites), three, orient)
                    mb, mp = response(raw["measured"], len(sites), three, orient)
                    fields = dict(
                        n=n,
                        pos=p,
                        wb=wb,
                        wp=wp,
                        mb=mb,
                        mp=mp,
                        rearranged=c["alternative"][orient * 2 + 1],
                    )
                    if not n or abs(p - fields["rearranged"]) != 1:
                        raise ValueError("Wrong conditional change")
            linked.append(
                dict(
                    **records("anchored", name, tag, sites, rows, counts),
                    first=t["x"],
                    second=t["y"],
                    event_x=t["x_event"],
                    event_y=t["y_event"],
                    selected=int(pair is not None),
                    **context,
                    **fields,
                )
            )
    summary = []
    for role in ("measured", "original", "edited", "anchored"):
        for panel in ("R", "W", "all"):
            items = [
                r
                for r in whole + linked
                if r["source"] == role
                and (panel == "all" or r["window"].startswith(panel))
            ]
            wins = {r["window"] for r in items if r["sets"]}
            summary.append(
                dict(
                    panel=panel,
                    source=role,
                    matrices=len(items),
                    eligible=sum(r.get("selected", 1) for r in items),
                    windows=len(wins),
                    **{k: number(items, k) for k in TALLIES},
                    types=sum(r["sets"] for r in items),
                )
            )
    if (
        Counter(r["source"] for r in whole)
        != {"measured": 110, "original": 110, "edited": 742}
        or len(linked) != 742
    ):
        raise ValueError("Wrong inventory")
    return dict(summary=summary, matrices=whole, paired=linked)


def table(key, rows, write):
    dest = OUT / (key + ".csv")
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    current = stream.getvalue().encode("ascii")
    if write:
        OUT.mkdir(exist_ok=True)
        dest.write_bytes(current)
    elif dest.read_bytes() != current:
        raise ValueError("Recount mismatch in " + key)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = study()
    for key, rows in out.items():
        table(key, rows, args.write)
    for r in out["summary"]:
        if r["panel"] == "all":
            print(
                r["source"],
                r["sets"],
                "/",
                r["eligible"],
                "with all pairs preserved.",
                r["balanced"],
                "keeping row totals.",
                r["far"],
                "spaced by 50+ bases.",
            )


if __name__ == "__main__":
    main()
