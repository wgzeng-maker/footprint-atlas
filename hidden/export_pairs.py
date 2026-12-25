"""Export repeatable pair candidates from saved 64 + 128 draw comparisons."""

import argparse
from collections import Counter
import csv
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from pairs import cell_counts, splits
from triage import eligibility, load, save

SCHEMA = "http://graphml.graphdrawing.org/xmlns"
STATES = ("00", "01", "10", "11")
EDGE_FIELDS = [
    "edit",
    "left",
    "right",
    "pilot_shift",
    "check_shift",
    "peak",
    "whole_quiet",
    *(label + "_" + code for label in ("wt", "alt") for code in STATES),
]


def examine(w, t, guard=5, site_points=5, pair_points=10):
    """Every pair and direction is checked. A passing link is descriptive only."""
    p = w.positions["WT"]
    x, y = w.draws["WT"][:192], w.draws[t][:192]
    name = w.name + "-" + t
    row = dict(
        edit=name,
        window=w.name,
        version=t,
        source=w.source,
        guard=guard,
        site_points=site_points,
        pair_points=pair_points,
        ref_n=len(x),
        alt_n=len(y),
        original_sites=len(p),
        edited_sites=len(w.positions[t]),
    )
    if not np.array_equal(p, w.positions[t]):
        return dict(**row, status="grid_changed"), [], []
    keep = eligibility.distance(p, sorted(w.edited[t])) > guard
    row.update(retained=int(keep.sum()))
    if keep.sum() < 2:
        return dict(**row, status="few_sites"), [], []
    if min(len(x), len(y)) < 192:
        return dict(**row, status="few_draws"), [], []
    if (x[:, keep] < 0).any() or (y[:, keep] < 0).any():
        return dict(**row, status="missing_calls"), [], []
    p, x, y = p[keep], x[:, keep], y[:, keep]
    f, _, _, q, _ = splits(x, y)
    i, j = f.ij
    still = (abs(f.profile) * 100 <= f.n * site_points) & (
        abs(q.profile) * 100 <= q.n * site_points
    )
    repeat = (
        (f.same * q.same > 0)
        & (abs(f.same) * 100 >= f.n * pair_points)
        & (abs(q.same) * 100 >= q.n * pair_points)
    )
    selected = np.flatnonzero(repeat & still[i] & still[j])
    peak = int(abs(q.profile).argmax())
    row.update(
        status="scanned",
        pairs=len(i),
        repeated=int(repeat.sum()),
        links=len(selected),
        peak=int(p[peak]),
        peak_shift=q.profile[peak] / q.n,
        whole_quiet=int(still.all()),
    )
    edges = []
    for k in selected:
        a, b = i[k], j[k]
        counts = {}
        for label, v in (("wt", x[64:]), ("alt", y[64:])):
            counts.update(
                {
                    label + "_" + code: int(n)
                    for code, n in zip(STATES, cell_counts(v, a, b), strict=True)
                }
            )
        edges.append(
            dict(
                edit=name,
                left=int(p[a]),
                right=int(p[b]),
                pilot_shift=f.same[k] / f.n,
                check_shift=q.same[k] / q.n,
                peak=int(p[peak]),
                whole_quiet=int(still.all()),
                **counts,
            )
        )
    nodes = []
    if edges:
        chosen = np.unique(np.r_[i[selected], j[selected], peak])
        for k in chosen:
            nodes.append(
                dict(
                    edit=name,
                    position=int(p[k]),
                    pilot_change=f.profile[k] / f.n,
                    check_change=q.profile[k] / q.n,
                    largest_check=int(k == peak),
                )
            )
    return row, nodes, edges


def xml(row, nodes, edges):
    """Only the endpoints and the largest single-site change are drawn."""
    root = ET.Element("graphml", xmlns=SCHEMA)
    specs = {
        "graph": {
            "edit": "string",
            "source": "string",
            "guard": "int",
            "whole_quiet": "int",
            "site_points": "double",
            "pair_points": "double",
            "pairs": "int",
        },
        "node": {
            "position": "int",
            "pilot_change": "double",
            "check_change": "double",
            "largest_check": "int",
        },
        "edge": {
            "pilot_shift": "double",
            "check_shift": "double",
            **{k: "int" for k in EDGE_FIELDS if k.startswith(("wt_", "alt_"))},
        },
    }
    for kind, fields in specs.items():
        for name, vtype in fields.items():
            ET.SubElement(
                root,
                "key",
                {"id": name, "for": kind, "attr.name": name, "attr.type": vtype},
            )

    def add(element, fields, kind):
        for k in specs[kind]:
            ET.SubElement(element, "data", key=k).text = str(fields[k])

    graph = ET.SubElement(root, "graph", edgedefault="undirected", id="calls")
    ET.SubElement(
        graph, "desc"
    ).text = "Descriptive changes in agreement on individual model draws. Nodes show changes in protection. No binding or temporal mechanism is inferred."
    add(graph, row, "graph")
    for node in nodes:
        add(ET.SubElement(graph, "node", id=f"p{node['position']}"), node, "node")
    for edge in edges:
        add(
            ET.SubElement(
                graph, "edge", source=f"p{edge['left']}", target=f"p{edge['right']}"
            ),
            edge,
            "edge",
        )
    ET.indent(root, space="  ")
    return ET.tostring(root, encoding="utf-8", xml_declaration=True) + b"\n"


def export(windows, out, guard=5, site_points=5, pair_points=10):
    if not (guard >= -1 and 0 <= site_points <= 100 and 0 < pair_points <= 100):
        raise ValueError("Check the guard and point thresholds")
    if out.exists():
        raise FileExistsError("Choose a new output directory")
    results = []
    for w in windows:
        for t in sorted(w.edited):
            results.append(examine(w, t, guard, site_points, pair_points))
    if not results:
        raise ValueError("No edits to compare")
    out.mkdir(parents=True)
    save([r for r, n, e in results], out / "edits.csv")
    with (out / "links.csv").open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, EDGE_FIELDS, lineterminator="\n")
        writer.writeheader()
        for row, nodes, edges in results:
            if edges:
                writer.writerows(edges)
                (out / (row["edit"] + ".graphml")).write_bytes(xml(row, nodes, edges))
    return Counter(
        edits=len(results),
        unresolved=sum(r["status"] != "scanned" for r, n, e in results),
        graphs=sum(bool(e) for r, n, e in results),
        links=sum(len(e) for r, n, e in results),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--input", type=Path)
    mode.add_argument("--demo", action="store_true")
    mode.add_argument("--archive", action="store_true")
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--guard", type=int, default=5)
    cli.add_argument("--site-points", type=float, default=5)
    cli.add_argument("--pair-points", type=float, default=10)
    args = cli.parse_args()
    try:
        windows = (
            eligibility.archived(load())
            if args.archive
            else eligibility.supplied(args.input)
        )
        status = export(
            windows, args.out, args.guard, args.site_points, args.pair_points
        )
    except (KeyError, ValueError, TypeError, OSError) as exc:
        cli.error(str(exc))
    print(
        f"{status['edits']} edits, {status['unresolved']} unresolved. {status['links']} links in {status['graphs']} graphs."
    )
    print("Exploratory predictions only. The absence of a link is inconclusive.")


if __name__ == "__main__":
    main()
