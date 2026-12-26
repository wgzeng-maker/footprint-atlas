"""Command line for the double-edit arithmetic and prediction checks."""

from fractions import Fraction
from pathlib import Path

from . import combination_view as view, store


def add(commands):
    p = commands.add_parser(
        "combine",
        allow_abbrev=False,
        help="Screen pairs of single edits. Optional saved doubles check the forecasts.",
        description="Use the first 192 ordered predictions per version. Check when adding both changes to an original group probability produces a negative value.",
    )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--demo", action="store_true", help="Synthetic impossible-triangle example"
    )
    group.add_argument(
        "--archive", action="store_true", help="Released mouse predictions"
    )
    group.add_argument(
        "--input", type=Path, help="Aligned JSON or native SMFNet v2 HDF5"
    )
    p.add_argument("--map", type=Path, help="HDF5 mapping TSV")
    p.add_argument(
        "--shared",
        action="store_true",
        help="Intersect changed single-edit grids explicitly",
    )
    select = p.add_mutually_exclusive_group()
    select.add_argument("--window", help="Inspect one region")
    select.add_argument("--combo", help="Combination ID, e.g. W04-C1211G+G1216A")
    p.add_argument(
        "--family",
        choices=tuple(view.LABELS),
        help="Family to print. All five are screened",
    )
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude positions this close to any single edit (default 5)",
    )
    for name, width, minimum in (("short", 15, 3), ("long", 147, 10)):
        p.add_argument(
            "--" + name,
            type=int,
            nargs=2,
            metavar=("WIDTH", "MIN_SITES"),
            default=[width, minimum],
            help=f"Span width and minimum eligible positions (default {width} {minimum})",
        )
    p.add_argument(
        "--fraction",
        default="1/2",
        help="Protected fraction for both spans (default 1/2)",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="Write a new directory of tables, graphs and a self-contained HTML report",
    )


def run(args):
    from . import (
        combination_scan as sc,
        combination_forecast as fc,
        combination_report as rep,
        data,
    )
    from .patch_search import Span
    from .core import check

    source = "archive" if args.archive else "demo" if args.demo else "input"
    native = source == "input" and args.input.suffix.lower() in (".h5", ".hdf5")
    check(not args.map or native, "--map requires native HDF5")
    if args.out:
        check(
            not args.out.exists() and not args.out.is_symlink(),
            "Choose a new output directory",
        )
    try:
        fraction = Fraction(args.fraction)
    except (ZeroDivisionError, ValueError) as err:
        raise ValueError("Expected a positive fraction, e.g. 2/3") from err
    check(
        0 < fraction <= 1 and fraction.denominator <= 1_000_000,
        "Use a fraction above 0 and at most 1 with denominator at most 1000000",
    )
    spans = [
        Span(*v, fraction=fraction.as_integer_ratio()) for v in (args.short, args.long)
    ]
    kind = "native" if native else "json" if source == "input" else source
    raw = (
        [sc.demo()]
        if args.demo
        else data.files(kind, args.input, args.map, "both" if native else "predicted")
    )
    blocks = data.checked(raw, "predicted")
    combo = args.combo or ("demo-A45T+C55A" if args.demo and not args.window else None)
    doc = sc.screen(
        blocks,
        source,
        guard=args.guard,
        shared=args.shared,
        window=args.window,
        combo=combo,
        short=spans[0],
        long=spans[1],
    )
    fc.attach(sc.annotate(doc), blocks)
    view.display(
        doc, combo, args.window, args.family or ("triangle" if args.demo else "pair")
    )
    if args.out:
        with store.transaction(args.out) as stage:
            rep.dump(stage, doc)
        store.verify(args.out)
        print("Saved and verified", args.out)
