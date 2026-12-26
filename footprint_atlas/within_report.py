"""Write one two-level graph per window and a portable archive of selected counts."""

from . import __version__, data, network, store, web
from .core import check
from . import within_scan as scan, within_view as view


def graph(path, rows):
    fields = {
        "graph": dict(meaning="string"),
        "node": dict(
            kind="string",
            label="string",
            position="long",
            call="long",
            status="string",
            edit="string",
            both_measured="long",
            original_molecules="long",
        ),
        "edge": dict(
            cohort="string",
            from_n="long",
            from_count="long",
            to_n="long",
            to_count="long",
            original="double",
            edited="double",
            change="double",
            possible_low="double",
            possible_high="double",
            direction="string",
            fixed_odds_rate="double",
            measured_n="long",
            measured_pos="long",
            measured_min_n="long",
            measured_max_n="long",
            measured_low="double",
            measured_high="double",
            row_drop_bound="double",
            block_drop_bound="double",
        ),
    }
    with store.text_output(path) as f:
        f.write(
            '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
        )
        for scope, keys in fields.items():
            for k, kind in keys.items():
                f.write(
                    f'<key id="{k}" for="{scope}" attr.name="{k}" attr.type="{kind}"/>\n'
                )
        f.write('<graph id="within" edgedefault="directed">\n')
        f.write(
            network.entries(
                dict(
                    meaning="Group shares then response rates within each group. Branches describe conditioning, without a temporal or causal direction."
                )
            )
            + "\n"
        )

        def node(id_, **info):
            f.write(f'<node id="{id_}">{network.entries(info)}</node>\n')

        def edge(a, b, kind, x, u, y, v, **info):
            before = x / u if u else None
            after = y / v if v else None
            change = after - before if u and v else None
            detail = network.entries(
                dict(
                    cohort=kind,
                    from_count=x,
                    from_n=u,
                    to_count=y,
                    to_n=v,
                    original=before,
                    edited=after,
                    change=change,
                    **info,
                )
            )
            f.write(f'<edge source="{a}" target="{b}">{detail}</edge>\n')

        for i, r in enumerate(rows):
            root = f"v{i}"
            wt = r.get("original", {})
            node(
                root,
                kind="edit",
                label=r["edit"],
                position=r["base"],
                status=r["status"],
                edit=r["edit"],
                both_measured=wt.get("complete"),
                original_molecules=wt.get("measured"),
            )
            if not r["qualified"]:
                continue
            for g in r["groups"]:
                part = root + "g" + str(g["group"])
                outcome = part + "y"
                event = r["x_event"] if g["group"] else 1 - r["x_event"]
                node(
                    part,
                    kind="group",
                    label=f"{r['x']} {view.state(event)}",
                    position=r["x"],
                    call=event,
                    edit=r["edit"],
                )
                node(
                    outcome,
                    kind="target",
                    label=f"{r['y']} {view.state(r['y_event'])}",
                    position=r["y"],
                    call=r["y_event"],
                    edit=r["edit"],
                )
                edge(
                    root, part, "group share", g["orig_n"], r["n"], g["edit_n"], r["n"]
                )
                edge(
                    part,
                    outcome,
                    "within group",
                    g["orig_pos"],
                    g["orig_n"],
                    g["edit_pos"],
                    g["edit_n"],
                    possible_low=g["low"],
                    possible_high=g["high"],
                    direction=g["direction"],
                    fixed_odds_rate=g["odds"],
                    **{k: v for k, v in g.items() if k.startswith("measured_")},
                    row_drop_bound=g.get("row_bound"),
                    block_drop_bound=g.get("block_bound"),
                )
        f.write("</graph>\n</graphml>\n")


def dump(base, doc):
    encoded = store.encode(doc)
    with store.text_output(base / view.FILE) as f:
        f.write(encoded + "\n")
    (base / "report.html").write_text(
        web.render(encoded, view="within"), encoding="utf-8", newline=""
    )
    (base / "networks").mkdir()
    edits = []
    early = []
    measurements = []
    groups = []
    table = []
    for w in doc["windows"]:
        name = w["window"]
        records = [r for r in doc["edits"] if r["window"] == name]
        table.append(
            dict(
                **{k: v for k, v in w.items() if k != "grid"},
                sites=len(w["grid"]),
                positions="|".join(map(str, w["grid"])),
            )
        )
        if records:
            graph(base / "networks" / (name + ".graphml"), records)
    for row in doc["edits"]:
        edit = row["edit"]
        edits.append(
            {k: v for k, v in row.items() if k not in ("original", "initial", "groups")}
        )
        if row.get("initial"):
            early.append(dict(edit=edit, **row["initial"]))
        if row.get("original"):
            wt = row["original"]
            measurements.append(
                dict(
                    edit=edit,
                    **{k: v for k, v in wt.items() if k != "cells"},
                    **{
                        "count_" + k: v
                        for k, v in zip(
                            ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx"),
                            wt["cells"],
                            strict=True,
                        )
                    },
                )
            )
        groups.extend(dict(edit=edit, **g) for g in row.get("groups", []))
    for stem, rows in (
        ("windows", table),
        ("edits", edits),
        ("groups", groups),
        ("original", measurements),
        ("first_check", early),
    ):
        store.save_rows(base / (stem + ".csv"), rows)


def run(args):
    if args.out:
        check(
            not args.out.is_symlink() and not args.out.exists(),
            "Choose a new output directory",
        )
    source = "archive" if args.archive else "demo" if args.demo else "input"
    native = source == "input" and args.input.suffix.lower() in (".h5", ".hdf5")
    check(not args.map or native, "--map requires a native HDF5 input")
    kind = "native" if native else "json" if source == "input" else source
    inputs = (
        [scan.example()]
        if source == "demo"
        else data.files(kind, args.input, args.map, "both" if native else "predicted")
    )
    doc = scan.run(
        data.checked(inputs, "predicted"),
        source,
        guard=args.guard,
        shared=args.shared,
        minimum=args.min_group,
        depth=args.rows,
        base_only=args.base_only,
    )
    doc.update(version=__version__, focus=args.edit, region=args.window)
    view.display(doc, args.edit, args.window, args.joint)
    if args.out:
        with store.transaction(args.out) as stage:
            dump(stage, doc)
        print("Saved  " + str(args.out))
