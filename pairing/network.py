"""Export the two original-DNA shortlists as annotated, undirected GraphML."""

import argparse
import csv
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / "results" / f"{name}.csv").open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def edges(window):
    grouped = {}
    for r in read("links"):
        if r["window"] != window:
            continue
        k = (int(r["left"]), int(r["right"]))
        rule = r.pop("rule")
        rank = r.pop("rank")
        if k not in grouped:
            grouped[k] = (r, {})
        record, labels = grouped[k]
        if r != record or rule in labels:
            raise ValueError("Inconsistent repeated nomination")
        labels[rule] = rank
    if not grouped:
        raise ValueError("Use a window from W00 to W99")
    for rule in ("blind", "coverage"):
        if sorted(int(v[1][rule]) for v in grouped.values() if rule in v[1]) != list(
            range(1, 6)
        ):
            raise ValueError("Missing or duplicate rank")
    return grouped


def graph(window):
    rows = edges(window)
    ns = "http://graphml.graphdrawing.org/xmlns"
    root = ET.Element("graphml", xmlns=ns)
    attrs = {
        "graph": {"question": "string", "window": "string"},
        "node": {
            "label": "string",
            "offset": "int",
            "read_count": "int",
            "protected": "int",
        },
        "edge": {
            "rank_model": "int",
            "rank_coverage": "int",
            "total": "int",
            "called": "int",
            "base": "double",
            "full": "double",
            "measured": "double",
            "minimum": "double",
            "maximum": "double",
            "has_score": "boolean",
            "defined_for_every_completion": "boolean",
            "sampling": "string",
            "robust": "string",
            **{
                "count_" + k: "int"
                for k in ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx")
            },
        },
    }
    for scope, vals in attrs.items():
        for k, typ in vals.items():
            ET.SubElement(
                root, "key", {"id": k, "for": scope, "attr.name": k, "attr.type": typ}
            )
    panel = ET.SubElement(root, "graph", id=window, edgedefault="undirected")

    def attach(target, fields):
        for key, val in fields.items():
            if val not in (None, ""):
                ET.SubElement(target, "data", key=key).text = str(val)

    attach(
        panel,
        dict(
            window=window,
            question="Original DNA only. Two reads differ at both positions. Are both protected calls on one read? Ranks highlight disagreements between forecasts. No contacts, edited measurements or time order are inferred.",
        ),
    )
    endpoints = {}
    for pair, (r, ranks) in rows.items():
        # Count observed sites even if the other endpoint was missing.
        for axis, offset in enumerate(pair):
            values = [
                sum(
                    int(r[cell])
                    for cell in ("00", "01", "10", "11", "0x", "1x", "x0", "x1")
                    if cell[axis] == digit
                )
                for digit in ("0", "1")
            ]
            if endpoints.setdefault(offset, values) != values:
                raise ValueError("Contradictory site counts on overlapping edges")
    for offset, (a, b) in sorted(endpoints.items()):
        node = ET.SubElement(panel, "node", id="p" + str(offset))
        attach(
            node, dict(label=str(offset), offset=offset, read_count=a + b, protected=b)
        )
    for (left, right), (r, ranks) in sorted(rows.items()):
        label = "pair_" + str(left) + "_" + str(right)
        item = ET.SubElement(
            panel, "edge", id=label, source=f"p{left}", target=f"p{right}"
        )
        attach(
            item,
            dict(
                rank_model=ranks.get("blind"),
                rank_coverage=ranks.get("coverage"),
                has_score=str(r["support"] == "1").lower(),
                defined_for_every_completion=str(r["guaranteed"] == "1").lower(),
                **{
                    k: r[k.removeprefix("count_")]
                    for k in attrs["edge"]
                    if k.startswith("count_") or k in r
                },
            ),
        )
    ET.indent(root)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True) + b"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("window", help="W00 through W99, or all")
    parser.add_argument(
        "--out",
        required=True,
        type=Path,
        help="New GraphML path, or new directory for all windows",
    )
    args = parser.parse_args()
    try:
        if args.window.lower() == "all":
            items = {f"W{i:02d}": graph(f"W{i:02d}") for i in range(100)}
            args.out.mkdir(parents=True, exist_ok=False)
            for key, b in items.items():
                with (args.out / f"{key}.graphml").open("xb") as f:
                    f.write(b)
            print("100 undirected networks of selected forecast disagreements")
        else:
            one = graph(args.window.upper())
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with args.out.open("xb") as f:
                f.write(one)
            print(f"{args.window.upper()}   Original DNA, two shortlists combined")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
