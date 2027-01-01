"""Compare saved molecule calls in an offline research report."""

import argparse
import json
from pathlib import Path

from . import __version__


def triples_parser(commands):
    p = commands.add_parser(
        "triples",
        allow_abbrev=False,
        help="Inspect every three-site combination and test early examples on later draws.",
        description="Use an ordered 192-draw prediction panel with seed blocks of 16. The first 64 draws select triples. The next two sets of 64 check them.",
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", action="store_true", help="Saved mouse predictions")
    src.add_argument(
        "--demo", action="store_true", help="Constructed equal-pair example"
    )
    src.add_argument("--input", type=Path, help="Aligned JSON or native SMFNet v2 HDF5")
    p.add_argument("--map", type=Path, help="Native HDF5 mapping TSV")
    sel = p.add_mutually_exclusive_group()
    sel.add_argument("--window", help="Process only one window")
    sel.add_argument("--edit", help="Process only one single-edit ID")
    p.add_argument(
        "--sites",
        type=int,
        nargs=3,
        metavar=("LEFT", "MIDDLE", "RIGHT"),
        help="With --edit, inspect three retained sites in increasing order instead of screening",
    )
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude sites within this distance of any single edit in the window",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Allow intersection of changed assay grids",
    )
    p.add_argument(
        "--separation",
        type=int,
        default=50,
        help="Minimum gap for primary triples. Keep short-gap results separate",
    )
    p.add_argument(
        "--response",
        choices=("left", "middle", "right"),
        default="middle",
        help="Which of the three positions to inspect inside groups",
    )
    p.add_argument(
        "--joint",
        type=int,
        help="Try a different later count of 111 with the three pair tables fixed",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="New directory for tables, networks and a portable report",
    )


def association_parser(commands):
    p = commands.add_parser(
        "association",
        allow_abbrev=False,
        help="Check predicted changes in how two marks occur together across independent batches.",
        description="Use ordered predictions only. Assumes separate seed blocks of 16 in the same order for both sequences. The first 64 draws select links. The next 128 evaluate them.",
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--archive",
        action="store_true",
        help="Saved mouse predictions and original coverage",
    )
    src.add_argument("--demo", action="store_true", help="Synthetic software check")
    src.add_argument(
        "--input",
        type=Path,
        help="Aligned JSON or SMFNet v2 HDF5 with ordered model predictions",
    )
    p.add_argument("--map", type=Path, help="Native HDF5 region mapping TSV")
    p.add_argument("--window", help="Only this window")
    p.add_argument("--edit", help="One window-version ID")
    p.add_argument(
        "--pair",
        nargs=2,
        type=int,
        metavar=("LEFT", "RIGHT"),
        help="With --edit, show one specific pair, including short pairs",
    )
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Omit sites up to this many bases from an edit. Default 5",
    )
    p.add_argument(
        "--separation",
        type=int,
        default=50,
        help="Minimum distance in bases for summaries and highlights. Ledger includes shorter pairs",
    )
    p.add_argument(
        "--links",
        type=int,
        default=5,
        help="Number of pilot highlights per edit. Default 5",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Allow intersection of changed assay grids",
    )
    p.add_argument(
        "--common",
        action="store_true",
        help="Apply the guard around every edited base in each window",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="New directory for tables, integer pair ledgers and networks",
    )
    p.add_argument(
        "--all-links",
        action="store_true",
        help="Include every ledger edge in GraphML. Can make very large files",
    )
    return p


def within_parser(commands):
    p = commands.add_parser(
        "within",
        allow_abbrev=False,
        help="Screen single edits for changes inside groups of molecules.",
        description="Choose one ordered position pair per edit from 64 pilot draws, then test on separate ordered predictions. Keep the pairing of draws across versions. Filters select the display only.",
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--archive",
        action="store_true",
        help="Use the mouse archive and available follow-up draws",
    )
    src.add_argument(
        "--demo", action="store_true", help="Use an artificial two-position example"
    )
    src.add_argument(
        "--input", type=Path, help="Aligned JSON or SMFNet v2 HDF5 predictions"
    )
    p.add_argument("--map", type=Path, help="Native HDF5 mapping TSV")
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude positions within this radius of any single edit",
    )
    p.add_argument(
        "--min-group",
        type=int,
        default=5,
        help="Minimum size of each group in each 64-row pilot",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Compare the intersection when assay grids differ",
    )
    p.add_argument(
        "--rows",
        type=int,
        default=192,
        help="For external predictions, number of rows per version including pilot. Multiple of 32, at least 192",
    )
    p.add_argument(
        "--base-only",
        action="store_true",
        help="Use the first 192 rows for each archived version",
    )
    p.add_argument("--window", help="List one window in the terminal")
    p.add_argument("--edit", help="Inspect one window-edit ID")
    p.add_argument(
        "--joint",
        type=int,
        help="With --edit, try another number of edited rows with both events, holding site totals fixed",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="Save the entire run as offline HTML, GraphML and tables in a new directory",
    )
    return p


def parser():
    root = argparse.ArgumentParser(
        prog="footprint-atlas", description=__doc__, allow_abbrev=False
    )
    root.add_argument(
        "--version", action="version", version="Footprint Atlas " + __version__
    )
    commands = root.add_subparsers(dest="action", required=True)
    for action, helptext in (
        ("pilot", "Rank from the first 64 model draws and reserve an audit."),
        ("run", "Build a network report from supplied calls."),
    ):
        p = commands.add_parser(
            action, help=helptext, description=helptext, allow_abbrev=False
        )
        source = p.add_mutually_exclusive_group(required=True)
        source.add_argument(
            "--demo", action="store_true", help="Built-in synthetic cases"
        )
        source.add_argument(
            "--archive", action="store_true", help="Bundled mouse SMFNet predictions"
        )
        source.add_argument(
            "--input", type=Path, help="Aligned JSON or smfnet.samples v2 HDF5"
        )
        p.add_argument("--map", type=Path, help="HDF5 region mapping TSV")
        p.add_argument("--out", type=Path, required=True, help="New output directory")
        if action == "run":
            p.add_argument(
                "--resume",
                type=Path,
                help="Verify agreement with a saved pilot directory",
            )
            p.add_argument(
                "--targets", type=Path, help="Tab-separated window, label, start, stop"
            )
            p.add_argument(
                "--confirm",
                action="store_true",
                help="Test pilot nominations on independent, exchangeable measured rows. Requires --source both.",
            )
            p.add_argument(
                "--sensitivity",
                action="store_true",
                help="Repeat maps with alternative guards, thresholds and flank widths.",
            )
            p.add_argument(
                "--no-html", action="store_true", help="Skip the interactive viewer"
            )
        p.add_argument(
            "--source",
            dest="mode",
            choices=["predicted", "measured", "both"],
            help="Default predicted. Measured inputs must match their own DNA version.",
        )
        p.add_argument(
            "--rank",
            choices=["sites", "pairs", "window", "peak_site", "peak_pair"],
            help="Ranking rule, default sites",
        )
        p.add_argument(
            "--budget",
            type=int,
            help="Priority slots before audit, default ceil(287/790 of eligible)",
        )
        p.add_argument(
            "--audit",
            type=float,
            help="Random fraction of deferred edits to check, default 0.1",
        )
        p.add_argument("--seed", type=int, help="Audit sampling seed, default 8129")
        p.add_argument(
            "--guard",
            type=int,
            help="Exclude within this distance of an edit, default 5. Use -1 to keep all.",
        )
        p.add_argument(
            "--shared",
            action="store_true",
            default=None,
            help="Explore only overlapping sites when the measurement grid changes",
        )
        p.add_argument(
            "--radius",
            type=int,
            help="Width of each grouping flank in bases, default 192",
        )
        p.add_argument(
            "--threshold",
            type=int,
            help="High group minimum protection percent, default 50",
        )
        p.add_argument(
            "--min-sites",
            type=int,
            help="Site support per flank and outside, default 5",
        )
        p.add_argument(
            "--site-points",
            type=float,
            help="Quiet-site maximum change in percentage points, default 5",
        )
        p.add_argument(
            "--pair-points",
            type=float,
            help="Pair threshold in percentage points, default 10",
        )
    p = commands.add_parser(
        "show", help="Read a report or a specific pair in a terminal."
    )
    p.add_argument("directory", type=Path)
    p.add_argument("edit", nargs="?")
    p.add_argument(
        "--changes",
        action="store_true",
        help="Read the prediction network of edits sharing a pair. Optionally select an edit or window.",
    )
    p.add_argument(
        "--family",
        choices=("site", "pair", "short", "long", "triangle"),
        help="Readout family for combination reports",
    )
    p.add_argument(
        "--explain",
        choices=("sites", "more", "less"),
        help="Labels report for one edit. Print position decisions or all selected definitions.",
    )
    p.add_argument("--source", choices=["predicted", "measured"])
    from .compact_cli import trio_options

    trio_options(p)
    p.add_argument("--pair", type=int, nargs=2, metavar=("A", "B"))
    p.add_argument(
        "--compare",
        action="store_true",
        help="Compare two readout lists for one edit on a compact map",
    )
    p.add_argument("--site", type=int, help="Inspect one zero-based coordinate")
    p.add_argument(
        "--group",
        choices=("LL", "LH", "HL", "HH"),
        type=str.upper,
        help="Inspect positions within a group. Can be used with --site.",
    )
    p.add_argument(
        "--span",
        type=int,
        nargs=2,
        metavar=("START", "STOP"),
        help="Inspect a footprint placement [start, stop)",
    )
    p.add_argument("--window", help="List every edit in a window")
    p.add_argument(
        "--response",
        choices=("left", "middle", "right"),
        help="Which of the three positions to inspect inside groups",
    )
    p.add_argument(
        "--joint",
        type=int,
        help="For within or triples reports, try an alternative edited joint count",
    )
    p = commands.add_parser(
        "verify", help="Check for changed, missing or extra result files."
    )
    p.add_argument("directory", type=Path)
    p = commands.add_parser(
        "example", help="Write a small aligned input for local testing."
    )
    p.add_argument("--out", type=Path, required=True)
    p = commands.add_parser(
        "mixture",
        help="Check whether changes in pattern frequencies can explain two means.",
    )
    p.add_argument(
        "table", type=Path, help="CSV of pattern counts and means in the two samples"
    )
    p.add_argument(
        "--min-count", type=int, default=10, help="Sparse-pattern sensitivity cutoff"
    )
    p.add_argument(
        "--json", action="store_true", help="Print the numerical result as JSON"
    )
    p = commands.add_parser(
        "response",
        help="Bound the error of any fixed response to a set of pattern frequencies.",
    )
    p.add_argument("table", type=Path, help="CSV with sample,mean and pattern counts")
    p.add_argument(
        "--held", type=Path, help="Apply frozen sample weights to another replicate"
    )
    p.add_argument(
        "--json", action="store_true", help="Include numerical weights and contrasts"
    )
    p = commands.add_parser(
        "match",
        help="Compare two outcomes at matching binary patterns, allowing missing calls.",
    )
    p.add_argument("table", type=Path, help="CSV with pattern,outcome,early,late")
    p.add_argument(
        "--consistent",
        action="store_true",
        help="Tighten the lower limit and find a feasible completion. Requires NumPy.",
    )
    p.add_argument("--json", action="store_true", help="Print the result as JSON")
    association_parser(commands)
    within_parser(commands)
    triples_parser(commands)
    from . import resolution_cli, order_cli, patch_cli, combination_cli, coupling_cli
    from . import letter_cli, budget_cli, compact_cli

    coupling_cli.add(commands)
    resolution_cli.add(commands)
    order_cli.add(commands)
    patch_cli.add(commands)
    combination_cli.add(commands)
    letter_cli.add(commands)
    budget_cli.add(commands)
    compact_cli.add(commands)
    p = commands.add_parser(
        "labels",
        allow_abbrev=False,
        help="Select and check simple to unrestricted protection labels for single edits.",
        description="Use saved ordered 192-row predictions with seed blocks of 16. The screen trains on 64 draws and checks two crosses of later draws.",
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", action="store_true", help="Saved mouse predictions")
    src.add_argument("--demo", action="store_true", help="Constructed example")
    src.add_argument("--input", type=Path, help="Aligned JSON or native SMFNet v2 HDF5")
    p.add_argument("--map", type=Path, help="Native HDF5 region mapping")
    sel = p.add_mutually_exclusive_group()
    sel.add_argument("--edit", help="Only one single substitution")
    sel.add_argument("--window", help="Only one region")
    p.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Exclude this many bases around all single substitutions in a region",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        help="Use the intersection when versions have different grids",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="New directory for offline review, tables and GraphML networks",
    )
    return root


def build(args):
    from . import data, design, workflow, review, store

    resume = getattr(args, "resume", None)
    if args.map and not args.input:
        raise ValueError("--map requires a native HDF5 input")
    settings = {}
    if resume:
        store.verify(resume)
        settings = json.loads((resume / "plan.json").read_text(encoding="utf-8"))[
            "settings"
        ]
    for key in design.Settings.__dataclass_fields__:
        value = getattr(args, key)
        if value is not None:
            settings[key] = value
    cfg = design.Settings(**settings)
    source = (
        "archive"
        if args.archive
        else "demo"
        if args.demo
        else "native"
        if args.input.suffix.lower() in (".h5", ".hdf5")
        else "json"
    )
    if args.map and source != "native":
        raise ValueError("--map is only for .h5 or .hdf5 input")
    windows = data.checked(data.files(source, args.input, args.map, cfg.mode), cfg.mode)
    if getattr(args, "targets", None):
        data.read_targets(args.targets, windows)
    report = workflow.run(
        windows,
        cfg,
        args.out,
        pilot_only=args.action == "pilot",
        resume=resume,
        html=not getattr(args, "no_html", False),
        confirm=getattr(args, "confirm", False),
        sensitivity=getattr(args, "sensitivity", False),
    )
    review.overview(report)
    print("Results  " + str(args.out))
    if report.get("records"):
        first = min(
            (r for r in report["decisions"] if r.get("rank")),
            key=lambda r: r["rank"],
            default=report["records"][0],
        )
        print("Inspect  " + first["edit"] + "   or choose any edit in scores.csv")


def main(argv=None):
    cli = parser()
    args = cli.parse_args(argv)
    try:
        if (
            args.action == "show"
            and (args.compare or args.sides or args.trio)
            and (args.changes or not (args.directory / "compact.json.gz").is_file())
        ):
            raise ValueError(
                "--compare, --sides and --trio require a compact map and one edit"
            )
        if args.action == "show" and args.changes:
            from . import changes, store

            if (
                args.source
                or args.pair
                or args.group
                or args.span
                or args.family
                or args.explain
                or args.joint is not None
                or args.site is not None
                or args.response
            ):
                raise ValueError("Use --changes alone or with an edit or --window")
            files = store.verify(args.directory)["files"]
            if "changes.csv" not in files or "report.json.gz" not in files:
                raise ValueError(
                    "Use --changes on a complete prediction run built with the current version"
                )
            doc = changes.document(store.read_report(args.directory))
            changes.show(doc, args.edit, args.window)
        elif args.action == "compact":
            from . import compact_cli

            compact_cli.run(args)
        elif args.action == "show" and (args.directory / "compact.json.gz").is_file():
            from . import compact_cli

            compact_cli.reload(args)
        elif args.action == "budget":
            from . import budget_cli

            budget_cli.run(args)
        elif args.action == "show" and (args.directory / "budget.json").is_file():
            from . import budget_cli

            if (
                args.pair
                or args.family
                or args.explain
                or args.source
                or args.group
                or args.span
                or args.response
                or args.joint is not None
                or args.site is not None
                or (args.edit and args.window)
            ):
                raise ValueError("Budget reports support an edit or --window")
            budget_cli.display(budget_cli.read(args.directory), args.edit, args.window)
        elif args.action == "letters":
            from . import letter_cli

            letter_cli.run(args)
        elif args.action == "show" and (args.directory / "letters.json.gz").is_file():
            from . import letters

            if (
                args.edit
                or args.family
                or args.explain
                or args.source
                or args.group
                or args.span
                or args.response
                or args.joint is not None
            ):
                raise ValueError("Letter reports support --window, --site and --pair")
            letters.show(
                letters.load(args.directory), args.window, args.site, args.pair
            )
        elif args.action == "coupling":
            from . import coupling_cli

            coupling_cli.run(args)
        elif args.action == "show" and (args.directory / "coupling.json.gz").is_file():
            from . import coupling_cli

            if (
                args.window
                or args.family
                or args.explain
                or args.source
                or args.site is not None
                or args.group
                or args.span
                or args.response
                or args.joint is not None
            ):
                raise ValueError(
                    "Association checks support an optional edit and --pair"
                )
            coupling_cli.display(
                coupling_cli.read(args.directory), args.edit, args.pair
            )
        elif args.action == "combine":
            from . import combination_cli

            combination_cli.run(args)
        elif (
            args.action == "show"
            and (args.directory / "combinations.json.gz").is_file()
        ):
            from . import combination_view

            if (
                args.pair
                or args.source
                or args.site is not None
                or args.group
                or args.span
                or args.joint is not None
                or args.response
                or args.explain
            ):
                raise ValueError(
                    "Combination reports support a combination or --window and optionally --family"
                )
            combination_view.show(
                args.directory, args.edit, args.window, args.family or "pair"
            )
        elif args.action == "show" and args.family:
            raise ValueError("--family requires a combination report")
        elif args.action == "patch":
            from . import patch_cli

            patch_cli.run(args)
        elif args.action == "order":
            from . import order_cli

            order_cli.run(args)
        elif args.action == "labels":
            from . import label_screen

            label_screen.run(args)
        elif args.action == "show" and (args.directory / "labels.json.gz").is_file():
            from . import label_view

            if (
                args.pair
                or args.source
                or args.site is not None
                or args.group
                or args.span
                or args.joint is not None
                or args.response
            ):
                raise ValueError("Labels reports support an edit or --window")
            label_view.show(args.directory, args.edit, args.window, args.explain)
        elif args.action == "show" and args.explain:
            raise ValueError("--explain requires a labels report")
        elif args.action == "resolution":
            from . import resolution_cli

            resolution_cli.run(args)
        elif args.action == "triples":
            from . import triple_report

            triple_report.run(args)
        elif args.action == "show" and (args.directory / "triples.json.gz").is_file():
            from . import triple_view

            if (
                args.pair
                or args.source
                or args.site is not None
                or args.group
                or args.span
            ):
                raise ValueError(
                    "Triple reports support --window or an edit with optional --joint"
                )
            triple_view.show(
                args.directory, args.edit, args.window, args.joint, args.response
            )
        elif args.action == "show" and args.response:
            raise ValueError("--response requires a triples report")
        elif args.action == "within":
            from . import within_report

            within_report.run(args)
        elif args.action == "show" and (args.directory / "within.json.gz").is_file():
            from . import within_view

            if (
                args.pair
                or args.source
                or args.site is not None
                or args.group
                or args.span
            ):
                raise ValueError(
                    "Within reports support an edit, --window or --joint with an edit"
                )
            within_view.show(args.directory, args.edit, args.window, args.joint)
        elif args.action == "show" and args.joint is not None:
            raise ValueError("--joint requires a within or triples report")
        elif args.action == "association":
            from . import association_report

            association_report.run(args)
        elif args.action == "response":
            from . import response

            with args.table.open(encoding="utf-8-sig", newline="") as stream:
                if args.held is None:
                    summary = response.from_tables(stream)
                else:
                    with args.held.open(encoding="utf-8-sig", newline="") as held:
                        summary = response.from_tables(stream, held)
            if args.json:
                print(json.dumps(summary, allow_nan=False, indent=2))
            else:
                response.show(summary)
        elif args.action == "match":
            from . import matching

            with args.table.open(encoding="utf-8-sig", newline="") as stream:
                summary = matching.from_csv(stream, consistent=args.consistent)
            if args.json:
                print(json.dumps(summary, allow_nan=False, indent=2))
            else:
                matching.show(summary)
        elif args.action == "mixture":
            from . import mixture

            with args.table.open(encoding="utf-8-sig", newline="") as stream:
                summary = mixture.from_csv(stream, args.min_count)
            if args.json:
                print(json.dumps(summary, allow_nan=False, indent=2))
            else:
                mixture.show(summary)
        elif (
            args.action == "show" and (args.directory / "association.json.gz").is_file()
        ):
            from . import association_report

            if args.source or args.site is not None or args.group or args.span:
                raise ValueError(
                    "Association reports support --window, an edit ID or an edit with --pair"
                )
            association_report.show(args.directory, args.edit, args.window, args.pair)
        elif args.action == "show":
            from .review import show

            show(
                args.directory,
                args.edit,
                args.pair,
                args.source,
                site=args.site,
                group=args.group,
                span=args.span,
                window=args.window,
            )
        elif args.action == "verify":
            from .store import verify

            print(f"{len(verify(args.directory)['files'])} files match the manifest.")
        elif args.action == "example":
            from .core import demo

            with args.out.open("x", encoding="utf-8") as f:
                json.dump(demo(), f, indent=2)
                f.write("\n")
        else:
            build(args)
    except (ValueError, TypeError, KeyError, OSError, ImportError, OverflowError) as e:
        cli.error(str(e))
