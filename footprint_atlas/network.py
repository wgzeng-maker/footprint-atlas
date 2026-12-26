"""GraphML export for each edit. Counts are always available in the pair ledger."""

from xml.sax.saxutils import escape
from .pairs import extract_evidence
from . import profiles


DECLARATIONS = {
    "graph": {
        "edit": "string",
        "evidence": "string",
        "pair_status": "string",
        "group_status": "string",
        "tested": "long",
        "meaning": "string",
        "group_distance_min": "double",
        "group_distance_max": "double",
        "mask_min": "double",
        "mask_max": "double",
        "bracketed_min": "double",
        "bracketed_max": "double",
    },
    "node": {
        "label": "string",
        "kind": "string",
        "window": "string",
        "source_kind": "string",
        "map_status": "string",
        "position": "long",
        "wt_called": "long",
        "alt_called": "long",
        "wt_protected": "long",
        "alt_protected": "long",
        "pair_grid": "boolean",
        "group_grid": "boolean",
    },
    "edge": {
        "relation": "string",
        "pair_measure": "string",
        "repeat_status": "string",
        "pilot_shift": "double",
        "second_shift": "double",
        "third_shift": "double",
        "given_position": "long",
        "sites_min": "double",
        "sites_max": "double",
        "original_links_min": "double",
        "original_links_max": "double",
        "cutoff_points": "double",
        "definite": "long",
        "possible": "long",
        "total": "long",
        "outer_spread": "double",
        "outer_min": "double",
        "outer_max": "double",
        "minimum_change": "double",
        "maximum_change": "double",
        "large": "boolean",
        "quiet": "boolean",
        "pilot_choice": "boolean",
        "pilot_change": "double",
        "first_change": "double",
        "second_change": "double",
        "original_definite": "long",
        "alternative_definite": "long",
        "original_known": "long",
        "alternative_known": "long",
        **{
            f"paired_{version}_{label}": typ
            for version in ("wt", "alt")
            for label, typ in (
                ("same", "long"),
                ("split", "long"),
                ("guaranteed", "boolean"),
                ("q", "double"),
                ("low", "double"),
                ("high", "double"),
            )
        },
    },
}


def entries(attributes):
    parts = []
    for key, value in attributes.items():
        if value is None:
            continue
        s = str(value).lower() if isinstance(value, bool) else str(value)
        parts.append(f'<data key="{key}">{escape(s)}</data>')
    return "".join(parts)


def header(f):
    f.write(
        '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
    )
    for scope, fields in DECLARATIONS.items():
        for key, kind in fields.items():
            f.write(
                f'<key id="{key}" for="{scope}" attr.name="{key}" attr.type="{kind}"/>\n'
            )
    f.write('<graph id="atlas" edgedefault="undirected">\n')


def graph(path, record, table):
    meta = record["pairs"]
    calls = record["map"]
    predicted = record["source"] == "predicted"
    description = (
        "Repetition in held-out batches, or quiet endpoints in pilot and check. "
        if predicted
        else "Differences robust to all completions of missing pair calls on these rows. "
    )
    description += (
        "Groups summarize frequencies. Position links describe agreement. "
        "Within-group links compare every supported outside position, including unchanged ones. "
        "Pair examples compare the intervals permitted by separate counts, then "
        "original links, then all links. The conditioning position defines a subgroup. "
        "Repeated examples were chosen in the pilot and cleared the cutoff in both later blocks. "
        "Edges are undirected and exploratory."
    )
    with path.open("x", encoding="utf-8", newline="") as f:
        header(f)
        f.write(
            entries(
                dict(
                    edit=record["edit"],
                    evidence=record["source"],
                    pair_status=meta["status"],
                    group_status=calls["status"],
                    tested=meta["pairs"],
                    meaning=description,
                    group_distance_min=calls.get("distance", {}).get("low"),
                    group_distance_max=calls.get("distance", {}).get("high"),
                    mask_min=record.get("stress", {}).get("all", {}).get("low"),
                    mask_max=record.get("stress", {}).get("all", {}).get("high"),
                    bracketed_min=record.get("stress", {})
                    .get("bracketed", {})
                    .get("low"),
                    bracketed_max=record.get("stress", {})
                    .get("bracketed", {})
                    .get("high"),
                )
            )
            + "\n"
        )

        def node(key, **values):
            f.write(f'<node id="{key}">{entries(values)}</node>\n')

        def edge(u, v, **values):
            f.write(f'<edge source="{u}" target="{v}">{entries(values)}</edge>\n')

        for key, label in (("wt", "WT"), ("alt", record["version"])):
            node(key, label=label, kind="sequence")
        for group in calls["groups"]:
            node(group["state"], label=group["state"], kind="group")
        for site in record["sites"]:
            pos = site["position"]
            fields = {}
            for tag in ("wt", "alt"):
                if site[tag] is not None:
                    fields[tag + "_protected"], fields[tag + "_called"], _ = site[tag]
            node(
                "p" + str(pos),
                label=str(pos),
                kind="site",
                position=pos,
                pair_grid=site["pair_grid"],
                group_grid=site["group_grid"],
                **fields,
            )
        for group in calls["groups"]:
            for version in ("wt", "alt"):
                v = group[version]
                edge(
                    version,
                    group["state"],
                    relation="frequency",
                    definite=v["definite"],
                    possible=v["possible"],
                    total=v["n"],
                    outer_min=v["outside_low"],
                    outer_max=v["outside_high"],
                    outer_spread=v["sd"],
                )
        # Connect the group layer to the rest of the molecule. Exclude the
        # flanks used to select the group. There is no effect-size gate.
        if calls["status"] in ("complete", "bounded"):
            for item in profiles.rows(record):
                if item["zone"] == "outside" and item["change_low"] is not None:
                    edge(
                        item["state"],
                        "p" + str(item["position"]),
                        relation="within_group",
                        minimum_change=item["change_low"],
                        maximum_change=item["change_high"],
                        original_definite=item["wt_definite"],
                        alternative_definite=item["alt_definite"],
                        original_known=item["wt_called"],
                        alternative_known=item["alt_called"],
                    )
        for i, item in enumerate(meta.get("information", [])):
            if item["left"] is None:
                continue
            a, b = item["left"], item["right"]
            example = next(
                z for z in meta["examples"] if (z["left"], z["right"]) == (a, b)
            )
            sites, original, both = example["evidence"][i]
            edge(
                f"p{a}",
                f"p{b}",
                relation="pair_example",
                pair_measure=item["metric"],
                given_position={"within": a, "reverse": b}.get(item["metric"]),
                cutoff_points=item["points"],
                sites_min=sites[0],
                sites_max=sites[1],
                original_links_min=original[0],
                original_links_max=original[1],
                minimum_change=both[0],
                maximum_change=both[1],
            )
        for item in meta.get("repeat", []):
            if item["outcome"] not in ("linked", "repeated"):
                continue
            a, b = item["left"], item["right"]
            edge(
                f"p{a}",
                f"p{b}",
                relation="repeated_example",
                pair_measure=item["metric"],
                given_position={"within": a, "reverse": b}.get(item["metric"]),
                cutoff_points=item["points"],
                repeat_status=item["outcome"],
                pilot_shift=item["pilot_delta"],
                second_shift=item["second_delta"],
                third_shift=item["third_delta"],
            )
        for row in table[(table[:, 13:15] > 0).any(1)]:
            info = extract_evidence(row, meta["n_ref"], meta["n_alt"], predicted)
            edge(
                f"p{info['left']}",
                f"p{info['right']}",
                relation="agreement",
                minimum_change=info["low"],
                maximum_change=info["high"],
                large=info["large"],
                quiet=info["quiet"],
                pilot_choice=info["pilot_choice"],
                pilot_change=info["pilot"],
                first_change=info["first"],
                second_change=info["second"],
                **{
                    f"paired_{version}_{field}": value
                    for version in ("wt", "alt")
                    for field, value in info["paired_" + version].items()
                },
            )
        f.write("</graph>\n</graphml>\n")


def combined(path, records):
    """Group network across all alternatives. Each window has its own common labels."""
    from collections import defaultdict
    from .core import check

    groups = defaultdict(list)
    for record in records:
        groups[(record["window"], record["source"])].append(record)
    with path.open("x", encoding="utf-8", newline="") as f:
        header(f)
        f.write(
            entries(
                dict(
                    meaning="One set of groups per window and evidence type. Each edge counts the fraction of that version in the group. A missing edge can mean an unresolved map."
                )
            )
            + "\n"
        )
        for i, ((window, source), batch) in enumerate(groups.items()):
            common = dict(window=window, source_kind=source)

            def node(n, label, kind, status=None):
                payload = entries(
                    dict(common, label=label, kind=kind, map_status=status)
                )
                f.write(f'<node id="w{i}_{n}">{payload}</node>\n')

            def link(n, state, v):
                props = entries(
                    dict(
                        relation="frequency",
                        definite=v["definite"],
                        possible=v["possible"],
                        total=v["n"],
                        outer_min=v["outside_low"],
                        outer_max=v["outside_high"],
                        outer_spread=v["sd"],
                    )
                )
                f.write(
                    f'<edge source="w{i}_{n}" target="w{i}_{state}">{props}</edge>\n'
                )

            original = None
            for j, r in enumerate(batch):
                node(f"v{j}", r["edit"], "sequence", r["map"]["status"])
                states = r["map"]["groups"]
                if not states:
                    continue
                values = {g["state"]: g["wt"] for g in states}
                if original is None:
                    original = values
                    node("ref", window + " original", "sequence")
                    for label, v in original.items():
                        node(label, window + " " + label, "group")
                        link("ref", label, v)
                else:
                    check(
                        original == values, "A window has inconsistent reference groups"
                    )
                for g in states:
                    link(f"v{j}", g["state"], g["alt"])
            if original is None:
                node("ref", window + " original", "sequence", "unresolved")
        f.write("</graph>\n</graphml>\n")
