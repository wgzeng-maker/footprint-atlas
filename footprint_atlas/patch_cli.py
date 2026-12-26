"""Inspect a protection threshold with or without molecule linkage."""

from fractions import Fraction
import json
from pathlib import Path

from . import dominance as order, order_cli
from . import patch_bounds as b
from . import patch_law as law


def add(commands):
    p = commands.add_parser(
        "patch",
        allow_abbrev=False,
        help="Ask what protected stretches can be recovered from separate position totals.",
        description="Count a molecule when at least k of its selected positions show protection. Without links between positions, construct the sharp range of possible counts.",
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--demo",
        action="store_true",
        help="Constructed example with identical position counts and different molecules",
    )
    src.add_argument(
        "--table",
        type=Path,
        help="CSV with pattern,first,second counts. Use 1, 0 or ? for protected, accessible or unknown",
    )
    src.add_argument(
        "--totals",
        type=int,
        nargs="+",
        metavar="N_OR_COUNT",
        help="Number of molecules and protected totals for each site on those same molecules",
    )
    src.add_argument(
        "--input", type=Path, help="Aligned measured JSON or native HDF5 as in order"
    )
    p.add_argument("--edit", help="One DNA version with --input")
    p.add_argument("--map", type=Path, help="Native HDF5 mapping TSV")
    p.add_argument(
        "--guard",
        type=int,
        help="Exclude positions within this distance of a substitution with --input (default 5)",
    )
    p.add_argument(
        "--sites",
        type=int,
        nargs="+",
        help="Offsets in an input, or ordered column names in a count table",
    )
    p.add_argument(
        "--threshold",
        type=int,
        help="Number of protected positions required (default at least half)",
    )
    p.add_argument(
        "--witness",
        action="store_true",
        help="Show invented patterns attaining both separate-position endpoints",
    )
    p.add_argument(
        "--anchor",
        type=int,
        help="Compare within groups formed by one named position, using complete rows",
    )
    p.add_argument(
        "--exact",
        action="store_true",
        help="Small complete-row conditional test at all site totals and pooled patterns. Can be expensive for large tables",
    )
    p.add_argument(
        "--max-states",
        type=int,
        help="Search budget for an exact test (default 2,000,000 visited states)",
    )
    p.add_argument(
        "--json",
        action="store_true",
        help="Print counts and probability summaries as JSON",
    )


def synthetic():
    return (
        {"111": 1, "100": 1, "010": 1, "001": 1},
        {"000": 1, "110": 1, "101": 1, "011": 1},
    )


def from_args(args):
    if not args.input and (args.edit is not None or args.map or args.guard is not None):
        raise ValueError("--edit, --map and --guard go with --input")
    if args.input:
        rows, names, _ = order_cli.from_input(args, args.input)
    elif args.totals is not None:
        if len(args.totals) < 2 or args.exact or args.anchor is not None:
            raise ValueError("Use --totals N C1 C2 ... alone for unlinked counts")
        n, *totals = args.totals
        names = args.sites or list(range(1, len(totals) + 1))
        if len(names) != len(totals):
            raise ValueError("Need one name per column")
        columns = tuple(b.Tally(n, c, c) for c in totals)
        return order_cli.validate_sites(names), [columns], None
    else:
        rows = synthetic() if args.demo else order_cli.read_csv(args.table)
        names = args.sites or list(range(1, len(next(iter(rows[0]))) + 1))
    order_cli.validate_sites(names)
    columns = []
    for group in rows:
        order.counts(group, len(names))
        n = sum(group.values())
        cols = []
        for j in range(len(names)):
            a = sum(t for s, t in group.items() if s[j] == "1")
            u = sum(t for s, t in group.items() if s[j] == "?")
            cols.append(b.Tally(n, a, a + u))
        columns.append(tuple(cols))
    return names, columns, rows


def report_tail(q):
    a = q.p
    z = Fraction(sum(q.weights[: -q.low + 1]), q.scale)
    p = min(Fraction(1), 2 * min(a, z))
    return dict(
        shift_low=q.low,
        shift_high=q.high,
        possible=sum(w > 0 for w in q.weights),
        excess=float(q.excess),
        two_sided_p=float(p),
        fraction=str(p),
    )


def calculate(args):
    if args.max_states is not None and (not args.exact or args.max_states < 1):
        raise ValueError("--max-states requires --exact and a positive budget")
    names, columns, rows = from_args(args)
    k = (len(names) + 1) // 2 if args.threshold is None else args.threshold
    groups = []
    histograms = []
    linked = []
    loose = []
    for i, cols in enumerate(columns):
        patch = b.Block(k, cols)
        unmapped = patch.bounds()
        loose.append(unmapped)
        item = dict(
            n=patch.n,
            site_counts=[[s.lo, s.hi] for s in cols],
            separate=[unmapped.lo, unmapped.hi],
            shuffled=list(b.shuffled([patch])),
        )
        if rows is not None:
            lo, hi, complete = order.counts(rows[i], len(names))
            f = order.Label(threshold=k)
            a, c = f.count(lo), f.count(hi)
            linked.append(b.Tally(patch.n, a, c))
            item.update(
                linked=[a, c], unresolved=c - a, complete=sum(complete.values())
            )
            histograms.append(complete)
        if args.witness:
            item["witnesses"] = [
                b.compact_witness(patch.totals(end), patch.n, k, t)
                for end, t in ((False, unmapped.lo), (True, unmapped.hi))
            ]
        groups.append(item)
    source = (
        "constructed"
        if args.demo
        else ("totals" if args.totals else ("measured" if args.input else "table"))
    )
    out = dict(source=source, sites=names, threshold=k, groups=groups)
    if rows is not None:
        out["linked_change"] = list(map(float, b.effect([linked], 1)))
        out["separate_change"] = list(map(float, b.effect([loose], 1)))
        if args.anchor is not None or args.exact:
            if any(not sum(h.values()) for h in histograms):
                raise ValueError(
                    "The conditional comparison needs complete rows for both versions"
                )
        if args.anchor is not None:
            if args.anchor not in names:
                raise ValueError("Choose an anchor from the selected positions")
            bit = 1 << (len(names) - 1 - names.index(args.anchor))
            cells = [law.anchor_table(h, k, bit) for h in histograms]
            out["anchor"] = dict(
                site=args.anchor, cells=cells, **report_tail(law.anchor_shift(*cells))
            )
        if args.exact:
            out["all_sites"] = report_tail(
                law.allocations(
                    *histograms, k, state_budget=args.max_states or 2_000_000
                )
            )
    return out


def span(values):
    a, b = values
    return str(a) if a == b else f"{a} to {b}"


def display(report):
    if report["source"] == "constructed":
        print("CONSTRUCTED EXAMPLE    Both versions have identical position totals.")
    print(
        f"High means at least {report['threshold']} of {len(report['sites'])} positions are protected."
    )
    for label, g in zip(("First", "Second"), report["groups"]):
        print(f"\n{label}    {g['n']} molecules")
        print(
            "  Protected totals         "
            + "   ".join(span(v) for v in g["site_counts"])
        )
        if "linked" in g:
            print("  High on recorded rows    " + span(g["linked"]))
            print(f"  Unresolved labels        {g['unresolved']}")
        print("  High from totals alone   " + span(g["separate"]))
        if "witnesses" in g:
            print(
                "  Constructed examples preserving totals after filling missing calls"
            )
            for tag, example in zip(("Low ", "High"), g["witnesses"], strict=True):
                print(
                    "    "
                    + tag
                    + "    "
                    + "  ".join(f"{word} x {n}" for word, n in example.items())
                )
    if "linked_change" in report:
        print("\nChange in high frequency, second minus first, in percentage points")
        for name, key in (
            ("Recorded rows", "linked_change"),
            ("Separate totals", "separate_change"),
        ):
            print(f"  {name:<23}  " + span([f"{100 * x:+.2f}" for x in report[key]]))
    print("\nRanges cover missing calls or discarded linkage, without sampling error.")
    if "anchor" in report or "all_sites" in report:
        print("\nConditional checks on complete rows only. Unadjusted two-sided tails.")
        n, m = [g["complete"] for g in report["groups"]]
        print(f"First    {n} complete       Second    {m} complete")
        for key in ("anchor", "all_sites"):
            if key not in report:
                continue
            result = report[key]
            title = "Fixed sites and pooled patterns"
            if key == "anchor":
                title = f"Within groups at position {result['site']}"
                for name, j in (("Accessible", 0), ("Protected", 2)):
                    rates = []
                    for cols in result["cells"]:
                        count = cols[j] + cols[j + 1]
                        rates.append(f"{cols[j + 1]}/{count}" if count else "no rows")
                    print(f"  {name:<13} high   {rates[0]:>10}   {rates[1]:>10}")
            p = (
                f"p = {result['two_sided_p']:.5g}"
                if result["possible"] > 1
                else "fixed answer"
            )
            print(f"  {title}    {p}")
        print("Requires independent sampling and a label chosen before testing.")


def run(args):
    report = calculate(args)
    if args.json:
        print(json.dumps(report, allow_nan=False))
    else:
        display(report)
