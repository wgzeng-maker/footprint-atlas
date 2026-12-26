"""Exact limits on protection labels, with explicit uncertainty at unobserved sites."""

import csv
from collections import Counter
from fractions import Fraction
import json
import re
from itertools import product
from pathlib import Path

from . import dominance as order, calibration
from .link_evidence import gap, tipping, opposed


def add(commands):
    p = commands.add_parser(
        "order",
        allow_abbrev=False,
        help="Measure how protection summaries depend on the annotation and on missing calls.",
        description="Compare increasing labels on shared sites. A 1 means protection, 0 accessibility and ? unknown. Each position may instead count accessibility as positive with --flip.",
    )
    p.add_argument(
        "--max-opposing",
        type=int,
        help="For two sites, cap the number of incomplete molecules opposing the complete-case sign",
    )
    s = p.add_mutually_exclusive_group(required=True)
    s.add_argument("--table", type=Path, help="CSV with pattern,first,second counts")
    s.add_argument("--input", type=Path, help="Aligned measured JSON or SMFNet HDF5")
    s.add_argument("--demo", action="store_true", help="Small constructed example")
    p.add_argument(
        "--held",
        type=Path,
        help="Separate table or measured input to check fixed rules",
    )
    p.add_argument("--edit", help="Select a DNA version with --input")
    p.add_argument("--map", type=Path, help="HDF5 region mapping with --input")
    p.add_argument(
        "--sites",
        nargs="+",
        type=int,
        help="Offsets with --input, or one numeric name per CSV column position",
    )
    p.add_argument(
        "--guard",
        type=int,
        help="Exclude offsets this close to a substitution with --input (default 5)",
    )
    p.add_argument(
        "--flip",
        nargs="+",
        type=int,
        help="Treat accessible calls as positive at these positions",
    )
    p.add_argument(
        "--rule",
        action="append",
        help="Require listed positions. Use commas for AND, | for OR, e.g. '1,3|2'. Repeat to compare rules.",
    )
    p.add_argument(
        "--threshold",
        action="append",
        type=int,
        help="Require at least this many positive sites. Repeat to compare.",
    )
    p.add_argument(
        "--targets",
        nargs=2,
        metavar=("FIRST", "SECOND"),
        help="Two observed rates to try to match with the same bounded score",
    )
    p.add_argument(
        "--json",
        action="store_true",
        help="Include counts, rules and intervals as JSON",
    )


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        data = csv.reader(f, strict=True)
        if next(data, None) != ["pattern", "first", "second"]:
            raise ValueError("Expected a header of pattern,first,second")
        columns = [{}, {}]
        for i, row in enumerate(data, 2):
            if (
                len(row) != 3
                or row[0] in columns[0]
                or any(not (t.isascii() and t.isdigit()) for t in row[1:])
            ):
                raise ValueError(
                    f"Use unique patterns and two nonnegative integer counts at line {i}"
                )
            for h, k in zip(columns, row[1:], strict=True):
                h[row[0]] = int(k)
        if not columns[0]:
            raise ValueError("Empty count table")
    return columns


def validate_sites(sites):
    if not sites or sorted(set(sites)) != sites or min(sites) < 0:
        raise ValueError("Use distinct nonnegative site names in increasing order")
    return sites


def from_input(args, path):
    import numpy as np
    from . import data

    if not args.edit:
        raise ValueError("--input requires --edit")
    native = path.suffix.lower() in (".h5", ".hdf5")
    if args.map and not native:
        raise ValueError("--map requires HDF5 input")
    selected = [
        (w, k)
        for w in data.checked(
            data.files("native" if native else "json", path, args.map, "measured"),
            "measured",
        )
        for k in w.edits
        if w.key(k) == args.edit
    ]
    if len(selected) != 1:
        raise ValueError("No matching edit")
    w, k = selected[0]
    guard = 5 if args.guard is None else order.integer(args.guard)
    eligible = sorted(
        int(p)
        for p in (set(w.positions[k]) & set(w.positions["WT"])) - set(w.uncertain)
        if all(abs(int(p) - int(e)) > guard for e in w.edits[k])
    )
    sites = validate_sites(args.sites or eligible)
    if set(sites) - set(eligible):
        raise ValueError("Use only shared, verified offsets outside the guard")
    h = []
    for tag in ("WT", k):
        calls = w.measured[tag][:, np.searchsorted(w.positions[tag], sites)]
        h.append(Counter("".join("01?"[int(j)] for j in x) for x in calls))
    return h, sites, w.sequence_hash


def load(args, held=False):
    if args.demo:
        if args.held:
            raise ValueError("--held takes a second file with --table or --input")
        raw = (
            {"00": 26, "01": 12, "10": 6, "11": 5, "1?": 1},
            {"00": 14, "01": 3, "10": 23, "11": 8, "?0": 2},
        )
        names = args.sites or [1, 2]
        fingerprint = None
    elif args.input:
        raw, names, fingerprint = from_input(args, args.held if held else args.input)
    else:
        raw = read_csv(args.held if held else args.table)
        names = args.sites or list(range(1, len(next(iter(raw[0]))) + 1))
        fingerprint = None
    sites = validate_sites(names)
    flip = args.flip or []
    if len(flip) != len(set(flip)) or set(flip) - set(sites):
        raise ValueError("Flip only distinct retained sites")
    masks = set(flip)
    out = []
    for hist in raw:
        new = {}
        for word, count in hist.items():
            if len(word) != len(sites) or set(word) - set("01?"):
                raise ValueError("Use one 0, 1 or ? per site in every pattern")
            positive = "".join(
                str(1 - int(bit)) if k in masks and bit != "?" else bit
                for bit, k in zip(word, sites, strict=True)
            )
            new[positive] = count
        out.append(new)
    return out, sites, fingerprint


def rule(spec, sites):
    bits = {str(k): 1 << (len(sites) - j - 1) for j, k in enumerate(sites)}
    result = []
    for group in spec.split("|"):
        names = group.split(",")
        if len(set(names)) != len(names) or any(k not in bits for k in names):
            raise ValueError(
                "Use distinct retained site names in each group, for example '1,2|3'"
            )
        result.append(sum(bits[k] for k in names))
    return order.Label(tuple(result))


def outcome(f, h):
    lo, hi, cc = h
    a, b, n = f.count(lo), f.count(hi), sum(lo.values())
    return dict(
        yes=a,
        no=n - b,
        unknown=b - a,
        n=n,
        complete_yes=f.count(cc),
        complete_n=sum(cc.values()),
    )


def rates(f, hist, sign):
    values = [outcome(f, h) for h in hist]
    lo, hi = order.bounds(*hist, sign)
    return dict(
        first=values[0],
        second=values[1],
        min=float(lo.effect(f)),
        max=float(hi.effect(f)),
    )


def summary(r, f, sites, sample, held, sign):
    row = dict(event=f.describe(sites), **rates(f, sample, sign))
    if held:
        row["held"] = rates(f, held, sign)
        if r:
            lo, hi = order.bounds(*held, sign)
            row["held"]["all_tied_min"] = float(r.extremes(lo)[0])
            row["held"]["all_tied_max"] = float(r.extremes(hi)[1])
    return row


def pair(rows, limit=None):
    table = [rows.get(a + b, 0) for a, b in product("01?", repeat=2)]
    x, y = gap(table), tipping(table)

    def as_float(z):
        return None if z is None else float(z)

    return dict(
        cells=table,
        complete=x.complete,
        total=x.total,
        defined=x.guaranteed,
        observed=as_float(x.observed),
        low=as_float(x.lower),
        high=as_float(x.upper),
        sign=y.sign,
        missing=y.incomplete,
        required=y.required,
        maximum=None if limit is None else min(limit, y.incomplete),
        worst=None if limit is None else as_float(opposed(table, limit)),
        witness=y.witness,
    )


def compat(targets, hist):
    if any(
        len(x) > 72 or not re.fullmatch(r"(?:[0-9]+(?:/[0-9]+|\.[0-9]*)?|\.[0-9]+)", x)
        for x in targets
    ):
        raise ValueError("Use a decimal or fraction for each target rate")
    try:
        a, b = map(Fraction, targets)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("Specify two rates between 0 and 1") from exc
    if not 0 <= min(a, b) <= max(a, b) <= 1:
        raise ValueError("Use rates between 0 and 1")
    p, q = hist if a >= b else reversed(hist)
    out = dict(first=float(a), second=float(b))
    for key, monotone in (("increasing_error", True), ("arbitrary_lower_bound", False)):
        z = calibration.optimistic(p, q, monotone=monotone).fit(max(a, b), min(a, b))
        out[key] = float(z.error)
    return out


def compare(args):
    if not args.input and (args.map or args.edit or args.guard is not None):
        raise ValueError("--map, --edit and --guard apply to --input")
    raw, sites, fingerprint = load(args)
    hist = [order.counts(v) for v in raw]
    held = None
    if args.held:
        if args.held.samefile(args.input or args.table):
            raise ValueError("Supply a separate held file")
        check, names, code = load(args, True)
        if sites != names or fingerprint != code:
            raise ValueError(
                "Use the same sequences and retained positions in both files"
            )
        held = [order.counts(v) for v in check]
    doc = dict(
        source="constructed"
        if args.demo
        else "measured"
        if args.input
        else "supplied counts",
        edit=args.edit,
        sites=sites,
        flipped=args.flip or [],
        directions={},
        rules=[],
    )
    for direction, sign in (("more", 1), ("less", -1)):
        scores = {}
        for name, r in zip(
            ("guaranteed", "optimistic"), order.bounds(*hist, sign), strict=True
        ):
            f, _ = r.best()
            scores[name] = summary(r, f, sites, hist, held, sign)
        doc["directions"][direction] = scores
    for spec in args.rule or ():
        doc["rules"].append(summary(None, rule(spec, sites), sites, hist, held, 1))
    for t in args.threshold or ():
        if t < 1 or t > len(sites):
            raise ValueError("A threshold must fit the site count")
        doc["rules"].append(
            summary(None, order.Label(threshold=t), sites, hist, held, 1)
        )
    if args.max_opposing is not None and (len(sites) != 2 or args.max_opposing < 0):
        raise ValueError(
            "--max-opposing needs exactly two sites and a nonnegative limit"
        )
    if len(sites) == 2:
        doc["pair"] = [pair(x, args.max_opposing) for x in raw]
    if args.targets:
        doc["calibration"] = compat(args.targets, hist)
    return doc


def points(v):
    return "undefined" if v is None else f"{100 * v:+.2f}"


def show(doc):
    print(f"PROTECTION RULES   {doc['source']}   {len(doc['sites'])} positions")
    print("Sites", *doc["sites"])
    if doc["flipped"]:
        print("Positive when accessible", *doc["flipped"])
    print(
        "More = second minus first. Less = first minus second. Differences in percentage points."
    )

    def describe(name, v):
        print(
            f"  {name:<12} {points(v['min']):>7} to {points(v['max']):>7}   {v['event']}"
        )
        if "held" in v:
            h = v["held"]
            print(f"   Later check    {points(h['min'])} to {points(h['max'])}")
            if "all_tied_min" in h:
                print(
                    f"   All tied rules {points(h['all_tied_min'])} to {points(h['all_tied_max'])}"
                )

    print(
        "Guaranteed chooses the best worst case. Optimistic chooses the best possible case."
    )
    for k, rows in doc["directions"].items():
        print(k.upper())
        for name, row in rows.items():
            describe(name, row)
    if doc["rules"]:
        print("SUPPLIED RULES   Second minus first")
    for row in doc["rules"]:
        describe("Your rule", row)
    if "pair" in doc:
        print(
            "Second site given first positive versus first negative. Values in points."
        )
        for side, x in zip(("First", "Second"), doc["pair"], strict=True):
            print(
                f"  {side}   {x['complete']}/{x['total']} complete   {points(x['observed'])}   all fillings {points(x['low'])} to {points(x['high'])}"
            )
            if not x["defined"]:
                print("   One conditioning group can be empty.")
            if x["worst"] is not None:
                print(
                    f"   Worst gap if at most {x['maximum']} of {x['missing']} incomplete calls oppose the sign   {points(x['worst'])} points"
                )
            if x["required"] is not None:
                what = "opposite" if x["sign"] > 0 else "matching"
                print(
                    f"   Erasing this sign requires {what} calls on at least {x['required']} of {x['missing']} incomplete rows."
                )
            elif x["sign"]:
                print("   No compatible filling erases the sign.")
    if "calibration" in doc:
        t = doc["calibration"]
        print(
            f"Minimum worst rate error with an increasing score   {100 * t['increasing_error']:.2f} points"
        )
        print(
            f"Lower bound with any score                          {100 * t['arbitrary_lower_bound']:.2f} points"
        )
    print(
        "Empirical bounds only. Missing calls can vary freely. No identification of proteins or kinetics."
    )


def run(args):
    try:
        d = compare(args)
    except csv.Error as exc:
        raise ValueError("Invalid CSV") from exc
    if args.json:
        print(json.dumps(d, allow_nan=False, indent=2))
    else:
        show(d)
