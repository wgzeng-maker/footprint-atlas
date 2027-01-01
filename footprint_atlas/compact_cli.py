"""Compare each single edit with its original over two later prediction batches."""

from pathlib import Path
from . import compact


def trio_options(p):
    p.add_argument(
        "--sides",
        action="store_true",
        help="Compare which outer position a middle call matches, for one edit on a compact map",
    )
    p.add_argument(
        "--trio",
        type=int,
        nargs=3,
        metavar=("LEFT", "MIDDLE", "RIGHT"),
        help="Inspect a specific ordered trio on a compact map",
    )


def add(commands):
    p = commands.add_parser(
        "compact",
        allow_abbrev=False,
        help="Scan all pairs and shorten the display while preserving each edit direction.",
        description=__doc__,
    )
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--archive",
        action="store_true",
        help="Released mouse predictions and measurements of original DNA",
    )
    g.add_argument(
        "--input", type=Path, help="Aligned prediction JSON or native SMFNet v2 HDF5"
    )
    p.add_argument("--map", type=Path, help="Required label mapping for native HDF5")
    p.add_argument(
        "--skip",
        type=int,
        default=64,
        help="Skip this many rows before two checks (default 64)",
    )
    p.add_argument(
        "--batch-size",
        type=int,
        default=64,
        help="Number of consecutive predictions per check (default 64)",
    )
    p.add_argument(
        "--points",
        type=int,
        default=10,
        help="Minimum agreement shift in both checks in percentage points",
    )
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude positions within this many bases of the edit. -1 keeps all",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Explicitly restrict changed grids to shared positions",
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--window", help="Print a window. The saved map still covers every window"
    )
    g.add_argument("--edit", help="Print one edit ID")
    trio_options(p)
    p.add_argument(
        "--compare",
        action="store_true",
        help="With --edit, compare the compact map and a ranking based on site percentages",
    )
    p.add_argument(
        "--pair",
        nargs=2,
        type=int,
        metavar=("LEFT", "RIGHT"),
        help="Inspect an arbitrary retained pair for --edit",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="New directory for an offline network, GraphML, count tables and CSV files",
    )


def run(args):
    from . import compact_scan, data
    from .core import check

    kind = (
        "archive"
        if args.archive
        else "native"
        if args.input.suffix.lower() in (".h5", ".hdf5")
        else "json"
    )
    check(bool(args.map) == (kind == "native"), "Provide --map with native HDF5 only")
    check(not args.pair or args.edit, "Use --pair with --edit")
    compact.validate_options(args.edit, args.pair, args.compare, args.sides, args.trio)
    if args.out:
        check(
            not args.out.exists() and not args.out.is_symlink(),
            "Choose a new output directory",
        )
    # Also retain any optional original reference calls in v2 files. An
    # absent reference is valid and never substituted by model predictions.
    mode = "both" if kind == "native" else "predicted"
    blocks = data.checked(data.files(kind, args.input, args.map, mode), "predicted")
    doc = compact_scan.screen(
        blocks,
        guard=args.guard,
        shared=args.shared,
        skip=args.skip,
        size=args.batch_size,
        points=args.points,
    )
    compact.show(
        doc, args.window, args.edit, args.pair, args.compare, args.sides, args.trio
    )
    if args.out:
        from .compact_report import save

        save(args.out, doc)
        print("Saved and verified", args.out)


def reload(args):
    if (
        args.family
        or args.explain
        or args.source
        or args.group
        or args.span
        or args.response
        or args.joint is not None
        or args.site is not None
        or (args.edit and args.window)
    ):
        raise ValueError("Use --window or an edit with one compact map query")
    compact.show(
        compact.load(args.directory),
        args.window,
        args.edit,
        args.pair,
        args.compare,
        args.sides,
        args.trio,
    )
