"""Compare alternate substitutions at each base. Never run the generating model."""

from pathlib import Path

from . import letters, store


def add(commands):
    p = commands.add_parser(
        "letters",
        allow_abbrev=False,
        help="Compare different substitutions at a single base across every retained pair.",
        description="Search every single-base replacement group on a fixed grid. Select from the first batch only. Measurements use one descriptive comparison.",
    )
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--archive",
        action="store_true",
        help="Released mouse model predictions and measured originals",
    )
    g.add_argument("--input", type=Path, help="Aligned JSON or native SMFNet v2 HDF5")
    p.add_argument("--map", type=Path, help="Window and version map for native HDF5")
    p.add_argument(
        "--source",
        choices=("predicted", "measured"),
        default="predicted",
        help="Which calls to compare (default predicted)",
    )
    p.add_argument(
        "--batch-size",
        type=int,
        help="Rows in each of three consecutive prediction batches (default 64)",
    )
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude sites at most this far from the base. -1 keeps all (default 5)",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Explicitly intersect grids when site presence changes",
    )
    p.add_argument(
        "--points",
        type=int,
        default=10,
        help="Minimum difference in agreement, in whole percentage points (default 10)",
    )
    p.add_argument(
        "--window",
        help="Print just this window. The saved report always covers all windows.",
    )
    p.add_argument(
        "--site", type=int, help="Print one edited position in this window, zero-based"
    )
    p.add_argument(
        "--pair",
        nargs=2,
        type=int,
        metavar=("LEFT", "RIGHT"),
        help="Inspect any retained pair at that position. This does not change selection.",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="New directory for the report, CSV files, network and offline explorer",
    )


def run(args):
    from . import data, letter_scan, letter_report
    from .core import check

    kind = (
        "archive"
        if args.archive
        else "native"
        if args.input.suffix.lower() in (".h5", ".hdf5")
        else "json"
    )
    check(
        (args.map is not None) == (kind == "native"),
        "Use --map with native HDF5 only. HDF5 requires --map.",
    )
    check(
        args.source == "predicted" or args.batch_size is None,
        "Use --batch-size for predictions only",
    )
    if args.out:
        check(
            not args.out.exists() and not args.out.is_symlink(),
            "Choose a new output directory",
        )
    raw = data.files(kind, args.input, args.map, args.source)
    doc = letter_scan.screen(
        data.checked(raw, args.source),
        source=args.source,
        shared=args.shared,
        guard=args.guard,
        points=args.points,
        batch_size=64 if args.batch_size is None else args.batch_size,
    )
    letters.show(doc, args.window, args.site, args.pair)
    if args.out:
        with store.transaction(args.out) as stage:
            letter_report.dump(stage, doc)
        store.verify(args.out)
        print("Saved and verified", args.out)
