"""Portable three-position reports. Only counts and projections are exported."""

from itertools import product
import sys
from . import __version__, data, network, store, web
from . import triple_scan as scan, triple_view as view
from .core import check
from .triple_groups import orient, ROLES


def flat(row, tests):
    out = {k: v for k, v in row.items() if k != "example"}
    out["status"] = view.status(row, tests)
    out["resolution"] = view.resolution(row, tests)
    e = row["example"]
    if e is None:
        return out
    obs = e["observed"]
    out.update(zip(("left", "middle", "right"), e["sites"], strict=True))
    out.update(zip(("pilot", "next", "last"), e["rank"], strict=True))
    out.update(
        direction=e["direction"],
        repeat=e["repeat"],
        support_1=e["support"][0] if e["support"] else None,
        support_2=e["support"][1] if e["support"] else None,
        tail_1=e["tails"][0] if e["tails"] else None,
        tail_2=e["tails"][1] if e["tails"] else None,
        bound=e["bound"],
        minimum=e["minimum"],
        primary_cutoff=0.05 / tests if row["band"] == "spaced" else None,
        recorded=obs["n"] if obs else None,
        complete=obs["complete"] if obs else None,
    )
    return out


def groups(r):
    """Allow any of the three sites to be the response."""
    if r["example"] is None:
        return
    for role in ROLES:
        e = orient(r["example"], role)
        for g, (a, b) in enumerate(
            zip(e["groups_before"], e["groups_after"], strict=True)
        ):
            out = dict(
                edit=r["edit"],
                band=r["band"],
                role=role,
                first=e["sites"][0],
                response=e["sites"][1],
                second=e["sites"][2],
                first_call=g // 2,
                second_call=g % 2,
                original_n=a["n"],
                original_marked=a["marked"],
                edited_n=b["n"],
                edited_marked=b["marked"],
                pair_low=b["low"],
                pair_high=b["high"],
            )
            if e["observed"] is not None:
                out.update(
                    {"recorded_" + k: v for k, v in e["observed"]["groups"][g].items()}
                )
            yield out


def graph(path, rows, tests):
    """One node represents a joint configuration query, linked to four groups."""
    schema = {
        "graph": {"meaning": "string"},
        "node": {
            "kind": "string",
            "label": "string",
            "status": "string",
            "resolution": "string",
            "support_1": "long",
            "support_2": "long",
            "base": "long",
            "left": "long",
            "middle": "long",
            "right": "long",
            "complete": "long",
            "recorded": "long",
        },
        "edge": {
            "relation": "string",
            "band": "string",
            "pilot": "double",
            "next": "double",
            "last": "double",
            "bound": "double",
            "minimum": "double",
            "primary_cutoff": "double",
            **{
                k: "long"
                for k in (
                    "first",
                    "second",
                    "response",
                    "first_call",
                    "second_call",
                    "original_n",
                    "original_marked",
                    "edited_n",
                    "edited_marked",
                    "pair_low",
                    "pair_high",
                    "recorded_n",
                    "recorded_marked",
                    "recorded_minimum",
                    "recorded_maximum",
                )
            },
            "recorded_low": "double",
            "recorded_high": "double",
        },
    }
    with store.text_output(path) as f:
        f.write(
            '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
        )
        for scope, attrs in schema.items():
            for k, v in attrs.items():
                f.write(
                    f'<key id="{k}" for="{scope}" attr.name="{k}" attr.type="{v}"/>\n'
                )
        f.write('<graph id="triples" edgedefault="directed">\n')
        f.write(
            network.entries(
                dict(
                    meaning="Edit to chosen sites to group. Counts describe predictions. Each later sequence uses 128 draws. Recorded cells describe original coverage. No kinetic or causal direction."
                )
            )
            + "\n"
        )

        def node(key, **info):
            f.write(f'<node id="{key}">{network.entries(info)}</node>\n')

        def link(source, target, relation, info):
            props = {k: v for k, v in info.items() if k in schema["edge"]}
            f.write(
                f'<edge source="{source}" target="{target}">'
                + network.entries(dict(relation=relation, **props))
                + "</edge>\n"
            )

        roots = {}
        for j, r in enumerate(rows):
            if r["edit"] not in roots:
                roots[r["edit"]] = f"v{j}"
                node(f"v{j}", kind="edit", label=r["edit"], base=r["base"])
            info = flat(r, tests)
            label = (
                " / ".join(map(str, r["example"]["sites"]))
                if r["example"]
                else "Unresolved"
            )
            node(
                f"s{j}",
                kind="triple",
                label=label,
                **{
                    k: v for k, v in info.items() if k in schema["node"] and k != "base"
                },
            )
            link(roots[r["edit"]], f"s{j}", "selection", info)
            for g, t in enumerate(groups(r)):
                node(
                    f"g{j}_{g}",
                    kind="group",
                    label=f"{g % 4:02b} at {t['first']} and {t['second']} for {t['response']}",
                )
                link(f"s{j}", f"g{j}_{g}", "protection within group", t)
        f.write("</graph>\n</graphml>\n")


def dump(base, doc):
    encoded = store.encode(doc)
    with store.text_output(base / view.FILE) as f:
        f.write(encoded + "\n")
    (base / "report.html").write_text(
        web.render(encoded, view="triples"), encoding="utf-8", newline=""
    )
    (base / "networks").mkdir()
    sites = []
    flags = []
    for w in doc["windows"]:
        name = w["window"]
        rows = [r for r in doc["panels"] if r["window"] == name]
        graph(base / "networks" / (name + ".graphml"), rows, doc["tests"])
        sites.extend(
            dict(window=name, recorded=w["recorded"], **v) for v in w["positions"]
        )
        flags.extend(
            dict(window=name, tag=k, available=n, used=192)
            for k, n in w["rows"].items()
            if k == "WT" or any(r["edit"] == name + "-" + k for r in rows)
        )
    store.save_rows(base / "sites.csv", sites)
    store.save_rows(base / "draws.csv", flags)
    store.save_rows(base / "screen.csv", [flat(r, doc["tests"]) for r in doc["panels"]])
    store.save_rows(base / "groups.csv", [g for r in doc["panels"] for g in groups(r)])
    counts = []
    measured = []
    for r in doc["panels"]:
        e = r["example"]
        if e is None:
            continue
        for source in ("original", "edited"):
            for stage, h in zip(("pilot", "next", "last"), e[source], strict=True):
                counts.append(
                    dict(
                        edit=r["edit"],
                        band=r["band"],
                        source=source,
                        stage=stage,
                        **{f"n{k:03b}": u for k, u in enumerate(h)},
                    )
                )
        if e["observed"] is not None:
            labels = ["n" + "".join(t) for t in product("01x", repeat=3)]
            measured.append(
                dict(
                    edit=r["edit"],
                    band=r["band"],
                    **dict(zip(labels, e["observed"]["table"], strict=True)),
                )
            )
    store.save_rows(base / "counts.csv", counts)
    store.save_rows(base / "recorded.csv", measured)


def run(args):
    if args.out:
        check(
            not args.out.is_symlink() and not args.out.exists(),
            "Choose a new output directory",
        )
    check(args.joint is None or args.edit, "--joint requires an edit")
    source = "archive" if args.archive else "demo" if args.demo else "input"
    native = source == "input" and args.input.suffix.lower() in (".h5", ".hdf5")
    check(not args.map or native, "--map requires a native HDF5 input")
    mode = "native" if native else "json" if source == "input" else source
    items = (
        [scan.demo()]
        if args.demo
        else data.files(mode, args.input, args.map, "both" if native else "predicted")
    )

    def update(n):
        if n % 10 == 0:
            print(f"Screened {n} windows.", file=sys.stderr, flush=True)

    doc = scan.run(
        data.checked(items, "predicted"),
        source,
        args.guard,
        args.shared,
        args.separation,
        args.edit,
        args.window,
        args.sites,
        update,
    )
    doc.update(version=__version__, response=args.response)
    view.display(doc, args.edit, args.window, args.joint, args.response)
    if args.out:
        with store.transaction(args.out) as stage:
            dump(stage, doc)
        print("Saved  " + str(args.out))
