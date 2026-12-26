"""Select simple or full protection rules on ordered draws and export the checks."""

from collections import defaultdict
from fractions import Fraction

import numpy as np

from . import (
    __version__,
    annotation as ann,
    data,
    shapes,
    triple_scan,
    link_evidence as le,
)
from . import label_view as view, store, network, web
from .core import check


def demo():
    """Construct opposite shifts in the fractions with either site and with both."""
    pos = np.array([12, 83, 120])
    hist = {"WT": [40, 2, 2, 20], "A42T": [5, 25, 28, 6]}
    versions = {}
    for t, h in hist.items():
        code = np.repeat(np.arange(4), h)
        batch = np.column_stack([code // 2, code % 2, np.arange(64) % 2])
        versions[t] = np.tile(batch, (3, 1))
    recorded = versions["WT"][:64].copy()
    recorded[::5, 1] = -1
    recorded[::7, 0] = -1
    return data.Block(
        "demo",
        0,
        150,
        {k: pos for k in versions},
        versions,
        {"WT": recorded},
        {"A42T": (42,)},
        "Constructed example with opposing labels",
        "synthetic",
    )


def mask_columns(f, width):
    bits = 0
    for x in f.clauses:
        bits |= x
    return [i for i in range(width) if bits & (1 << (width - 1 - i))]


def counts(x, cols, radix):
    digits = np.asarray(x[:, cols], int)
    if radix == 3:
        digits[digits == -1] = 2
    code = digits @ np.array([radix, 1])
    return np.bincount(code, minlength=radix**2).tolist()


def extra_link(extra, cols, sign, tests):
    if extra is None:
        return None
    x, y, family = extra
    ref, alt = ([counts(h, cols, 2) for h in np.split(a, 2)] for a in (x, y))
    both = le.crossed(ref, alt)
    tail = max(le.pair_law(ref[i], alt[1 - i]).tail(sign) for i in (0, 1))
    return dict(
        ref=ref,
        alt=alt,
        adjusted=float(min(1, 2 * tests * tail)),
        family=family,
        all_pairs=float(min(1, 2 * family * both.tail())),
    )


def pair_link(grid, v, entry, tests, extra):
    cols = mask_columns(entry.rule, len(grid.sites))
    if len(cols) != 2:
        return None
    kind = "or" if len(entry.rule.clauses) == 2 else "and"
    sites = grid.sites[cols].tolist()
    ref, alt = (
        [counts(x, cols, 2) for x in np.split(rows[:192], 3)]
        for rows in grid.versions[[0, v]]
    )
    sign = entry.sign * (-1 if kind == "or" else 1)
    laws = [le.pair_law(ref[i], alt[3 - i]) for i in (1, 2)]
    tail = max(law.tail(sign) for law in laws)
    floor = max(law.endpoint(sign) for law in laws)
    expected = (
        sum(entry.changes[1:]) + 2 * sign * sum(z.mean_shift for z in laws)
    ) / 128
    raw = coverage = None
    if grid.original is not None and len(grid.original):
        raw = counts(grid.original, cols, 3)
        gap = le.gap(raw)
        tip = le.tipping(raw)
        coverage = dict(
            total=gap.total,
            complete=gap.complete,
            low=None if gap.lower is None else float(gap.lower),
            high=None if gap.upper is None else float(gap.upper),
            guaranteed=gap.guaranteed,
            sign=tip.sign,
            required=tip.required,
        )
    return dict(
        kind=kind,
        sites=sites,
        ref=ref,
        alt=alt,
        recorded=raw,
        coverage=coverage,
        reserve=extra_link(extra, cols, sign, tests),
        conditional_p=float(tail),
        attainable=float(floor),
        expected=float(expected),
        adjusted=float(min(Fraction(1), 2 * tests * tail)),
        association=int(40 * tests * tail <= 1),
    )


def analyze(w, grid, v, tests, ref, extra=None):
    tag = grid.tags[v]
    rows = []
    if len(grid.sites):
        for entry in ann.choose(grid, v, ref):
            f = entry.rule
            piece = entry.record(tests)
            label = (
                f.describe(grid.sites)
                if entry.family != "full" or not f.clauses
                else f"{len(f.clauses)} clause" + ("s" if len(f.clauses) != 1 else "")
            )
            # Hexadecimal strings keep exact masks beyond the JavaScript integer limit.
            pieces = [format(c, "x") for c in f.clauses]
            link = (
                pair_link(grid, v, entry, tests, extra)
                if entry.family == "pair"
                else None
            )
            rows.append(dict(**piece, label=label, masks=pieces, pair=link))
    return dict(
        window=w.name,
        edit=w.key(tag),
        change=int(w.edits[tag][0]),
        positions=len(grid.sites),
        rules=rows,
    )


def scan(blocks, source, guard=5, shared=False, window=None, edit=None):
    from math import comb

    check(guard >= 0, "Guard must be nonnegative")
    check(not (window and edit), "Choose a window or an edit")
    total = sum(len(a) == 1 for w in blocks for a in w.edits.values())
    extra = {}
    if source == "archive":
        from .within_scan import supplements

        extra = supplements(blocks)
        family = sum(
            comb(
                sum(
                    abs(int(p) - int(change[0])) > guard and int(p) not in w.uncertain
                    for p in w.positions["WT"]
                ),
                2,
            )
            for w in blocks
            for tag, change in w.edits.items()
            if len(change) == 1 and tag in extra.get(w.name, {})
        )
    inventory = []
    entries = []
    for w in blocks:
        if not any(len(a) == 1 for a in w.edits.values()):
            continue
        if window and w.name != window:
            continue
        if edit and edit not in {w.key(k) for k in w.edits}:
            continue
        grid = shapes.prepare(w, guard, shared, minimum=1, keep_sparse=True)
        inventory.append(triple_scan.region(w, grid))
        ref = ann.measured(grid.original) if len(grid.sites) else None
        for v in triple_scan.choices(w, grid, edit):
            more = None
            tag = grid.tags[v]
            if tag in extra.get(w.name, {}):
                n = len(extra[w.name][tag])
                check(
                    n % 32 == 0
                    and n <= len(extra[w.name]["WT"])
                    and np.array_equal(w.positions[tag], w.positions["WT"]),
                    "Invalid extra rows",
                )
                ix = np.searchsorted(w.positions[tag], grid.sites)
                x, y = (extra[w.name][name][:n, ix] for name in ("WT", tag))
                more = x, y, family
            entries.append(analyze(w, grid, v, total, ref, more))
    check(entries, "No matching single substitution")
    return dict(
        format=view.FORMAT,
        version=__version__,
        source=source,
        guard=guard,
        shared=shared,
        tests=total,
        inventory=inventory,
        edits=entries,
    )


def graph(path, inventory, cases):
    """A directed annotation graph. A rule-to-site edge means that the rule uses a site."""
    attrs = dict(
        graph=dict(meaning="string"),
        node=dict(
            kind="string",
            label="string",
            position="long",
            measured="long",
            usage="string",
            edit="string",
            family="string",
            direction="string",
            passed="boolean",
            unknown="long",
            rule="string",
        ),
        edge=dict(
            role="string",
            change="double",
            early="double",
            first="double",
            second="double",
            low_tied="double",
            high_tied="double",
            association_test="double",
            ref_count="long",
            alt_count="long",
        ),
    )
    with store.text_output(path) as out:

        def line(text):
            out.write(text + "\n")

        line('<?xml version="1.0" encoding="UTF-8"?>')
        line('<graphml xmlns="http://graphml.graphdrawing.org/xmlns">')
        for scope, fields in attrs.items():
            for key, kind in fields.items():
                line(
                    f'<key id="{key}" for="{scope}" attr.name="{key}" attr.type="{kind}"/>'
                )
        line('<graph id="rules" edgedefault="directed">')
        line(
            network.entries(
                dict(
                    meaning="Selected model protection rules and their sites. Edges indicate definitions or predicted frequency differences. No physical paths."
                )
            )
        )

        def node(k, **data):
            line(f'<node id="{k}">{network.entries(data)}</node>')

        def edge(a, b, **data):
            line(f'<edge source="{a}" target="{b}">{network.entries(data)}</edge>')

        sites = []
        for h in inventory["positions"]:
            k = h["site"]
            node(
                f"s{k}",
                kind="site",
                label=str(k),
                position=k,
                usage=h["why"],
                measured=h["calls"],
            )
            if h["why"] == "retained":
                sites.append(k)
        for j, c in enumerate(cases):
            edit = c["edit"]
            node(f"e{j}", kind="edit", label=edit, edit=edit, position=c["change"])
            for i, r in enumerate(c["rules"]):
                sign = ann.SIGNS[r["direction"]]
                k = f"r{j}_{i}"
                node(
                    k,
                    kind="event",
                    label=r["label"],
                    edit=edit,
                    family=r["family"],
                    direction=r["direction"],
                    passed=bool(r["passed"]),
                    unknown=r["original_unknown"] if inventory["recorded"] else None,
                    rule="|".join(r["masks"]) if not r["threshold"] else r["label"],
                )
                lo, hi = sorted((sign * r["low"], sign * r["high"]))
                edge(
                    f"e{j}",
                    k,
                    role="prediction",
                    early=sign * r["early"],
                    change=sign * r["later"],
                    low_tied=lo,
                    high_tied=hi,
                    first=(r["first_alt"] - r["first_ref"]) / 64,
                    second=(r["second_alt"] - r["second_ref"]) / 64,
                    association_test=r["pair"]["adjusted"] if r["pair"] else None,
                )
                if r["threshold"]:
                    chosen = range(len(sites))
                else:
                    selected = 0
                    for mask in r["masks"]:
                        selected |= int(mask, 16)
                    chosen = [
                        a
                        for a in range(len(sites))
                        if selected >> (len(sites) - 1 - a) & 1
                    ]
                for a in chosen:
                    edge(k, f"s{sites[a]}", role="uses")
                if r["pair"]:
                    for t in range(4):
                        state = f"{k}_{t}"
                        node(state, kind="state", label=format(t, "02b"), edit=edit)
                        u, v = (
                            sum(x[t] for x in r["pair"][g][1:]) for g in ("ref", "alt")
                        )
                        edge(
                            k,
                            state,
                            role="pair pattern",
                            ref_count=u,
                            alt_count=v,
                            change=(v - u) / 128,
                        )
        line("</graph></graphml>")


def dump(base, doc):
    encoded = store.encode(doc)
    with store.text_output(base / view.FILE) as f:
        f.write(encoded + "\n")
    (base / "index.html").write_text(
        web.render(view.payload(doc), view="labels"), encoding="utf-8", newline=""
    )
    panels = defaultdict(list)
    detail = []
    for case in doc["edits"]:
        panels[case["window"]].append(case)
        tag = {k: v for k, v in case.items() if k != "rules"}
        for r in case["rules"]:
            flat = {k: v for k, v in r.items() if k not in ("masks", "pair")}
            detail.append(
                dict(
                    **tag,
                    **flat,
                    association_adjusted=r["pair"]["adjusted"] if r["pair"] else None,
                )
            )
    store.save_rows(base / "rules.csv.gz", detail)
    store.save_rows(base / "screen.csv", [view.outcome(c) for c in doc["edits"]])
    store.save_rows(
        base / "positions.csv",
        [
            dict(window=r["window"], **p)
            for r in doc["inventory"]
            for p in r["positions"]
        ],
    )
    graphs = base / "graphs"
    graphs.mkdir()
    for r in doc["inventory"]:
        graph(graphs / (r["window"] + ".graphml"), r, panels[r["window"]])


def run(args):
    source = "archive" if args.archive else "demo" if args.demo else "input"
    native = source == "input" and args.input.suffix.lower() in (".h5", ".hdf5")
    check(not args.map or native, "--map requires a native HDF5 input")
    if args.out:
        check(
            not args.out.exists() and not args.out.is_symlink(),
            "Choose a new output directory",
        )
    kind = "native" if native else "json" if source == "input" else source
    raw = (
        [demo()]
        if source == "demo"
        else data.files(kind, args.input, args.map, "both" if native else "predicted")
    )
    report = scan(
        data.checked(raw, "predicted"),
        source,
        args.guard,
        args.shared,
        args.window,
        args.edit,
    )
    view.display(report, args.edit, args.window)
    if args.out:
        with store.transaction(args.out) as stage:
            dump(stage, report)
        print("Saved ", args.out)
