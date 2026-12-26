"""Coverage and statistical resolution of a prespecified binary-pattern comparison."""

from fractions import Fraction
import json
from math import isfinite, log10, floor
from pathlib import Path
from . import resolution as stats


def add(commands):
    p = commands.add_parser(
        "resolution",
        allow_abbrev=False,
        help="Can these molecule counts test a difference beyond lower-order patterns?",
        description="Check a preselected comparison. With three sites, keep all pair tables fixed within each version and the pooled three-site histogram fixed across versions. Repeat the source option for independent strata.",
    )
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--depth",
        nargs=2,
        metavar=("REFERENCE", "ALTERNATIVE"),
        type=int,
        action="append",
        help="Complete molecules per version. Only the best possible tail is known.",
    )
    source.add_argument(
        "--counts",
        nargs=2,
        metavar=("REFERENCE", "ALTERNATIVE"),
        action="append",
        help="Complete word counts, e.g. 1,2,3,4 3,4,5,6 for two sites in 00,01,10,11 order.",
    )
    source.add_argument(
        "--input",
        type=Path,
        action="append",
        help="Aligned JSON or SMFNet HDF5 with measurements on both versions.",
    )
    p.add_argument("--order", type=int, help="Number of sites for --depth (default 3).")
    p.add_argument("--map", type=Path, help="HDF5 region mapping for --input.")
    p.add_argument("--edit", help="Version ID for --input, such as example-change.")
    p.add_argument(
        "--sites",
        type=int,
        nargs="+",
        help="With --input, increasing eligible readout offsets.",
    )
    p.add_argument(
        "--guard",
        type=int,
        help="With --input, omit offsets this close to the edit (default 5).",
    )
    p.add_argument(
        "--tests",
        type=int,
        default=1,
        help="Number of comparisons in the planned family (default 1).",
    )
    p.add_argument(
        "--direction",
        choices=("both", "up", "down"),
        default="both",
        help="Both doubles the smaller inclusive tail. Up means more all-protected calls in the alternative at fixed margins. Choose a direction independently of the counts.",
    )
    p.add_argument(
        "--alpha", default="0.05", help="Family error threshold, default 0.05."
    )
    p.add_argument("--json", action="store_true")


def measured(args):
    from . import data
    import numpy as np

    if not args.edit or not args.sites:
        raise ValueError("--input requires --edit and --sites")
    sites = args.sites
    if sorted(set(sites)) != sites or len(sites) > 16:
        raise ValueError("Use 1 to 16 distinct increasing site offsets")
    guard = 5 if args.guard is None else stats.count(args.guard)
    if len({(f.stat().st_dev, f.stat().st_ino) for f in args.input}) != len(args.input):
        raise ValueError("Use separate inputs for independent strata")
    fingerprint = None
    result = []
    total = []
    for path in args.input:
        native = path.suffix.lower() in (".h5", ".hdf5")
        if args.map and not native:
            raise ValueError("--map requires HDF5 inputs")
        blocks = data.checked(
            data.files("native" if native else "json", path, args.map, "measured"),
            "measured",
        )
        pick = [(w, k) for w in blocks for k in w.edits if w.key(k) == args.edit]
        if len(pick) != 1:
            raise ValueError("No matching edit")
        w, k = pick[0]
        if fingerprint is not None and fingerprint != w.sequence_hash:
            raise ValueError("The aligned sequences must agree across strata")
        fingerprint = w.sequence_hash
        if any(abs(x - y) <= guard for x in sites for y in w.edits[k]):
            raise ValueError("A selected site falls inside the edit guard")
        if set(sites).intersection(w.uncertain):
            raise ValueError("A selected position has uncertain assay eligibility")
        group = []
        sizes = []
        for tag in ("WT", k):
            pos = w.positions[tag]
            ix = np.searchsorted(pos, sites)
            if np.any(ix >= len(pos)) or not np.array_equal(pos[ix], sites):
                raise ValueError("Choose positions measurable on both versions")
            source = w.measured[tag]
            if not len(source):
                raise ValueError(
                    "Original and alternative measurements are both required"
                )
            a = source[:, ix]
            complete = a[(a >= 0).all(1)]
            code = complete.astype(np.int64) @ (1 << np.arange(len(sites) - 1, -1, -1))
            group.append(tuple(np.bincount(code, minlength=1 << len(sites)).tolist()))
            sizes.append(len(source))
        result.append(tuple(group))
        total.append(sizes)
    return result, total


def fmt(p):
    if p == 0:
        return "0"
    if p >= Fraction(1, 10**280):
        return f"{float(p):.8g}"
    v = log10(p.numerator) - log10(p.denominator)
    return f"{10 ** (v - floor(v)):.7f}e{floor(v)}"


def compute(args):
    if args.input is None and any(
        k is not None for k in (args.map, args.edit, args.sites, args.guard)
    ):
        raise ValueError("Use --map, --edit, --sites or --guard only with --input")
    if args.depth is None and args.order is not None:
        raise ValueError(
            "Use --order only with --depth. Other inputs specify the order."
        )
    try:
        if "e" in args.alpha.lower() and not 0 < float(args.alpha) < 1:
            raise ValueError
        alpha = Fraction(args.alpha)
    except (ZeroDivisionError, ValueError):
        raise ValueError(
            "Enter a family error threshold between zero and one"
        ) from None
    if not 0 < alpha < 1 or args.tests < 1:
        raise ValueError(
            "Use a positive number of tests and an error threshold between zero and one"
        )
    multiplier = 2 if args.direction == "both" else 1
    cutoff = alpha / args.tests
    tail_cutoff = cutoff / multiplier
    sign = {"up": 1, "down": -1, "both": None}[args.direction]
    result = None
    total = None
    if args.depth is not None:
        order = args.order if args.order is not None else 3
        sizes = args.depth
        source = "depth"
    else:
        if args.input is not None:
            raw, total = measured(args)
            source = "measured"
        else:
            raw = [
                tuple(tuple(int(x) for x in h.split(",")) for h in item)
                for item in args.counts
            ]
            source = "counts"
        if any(max(len(a), len(b)) > (1 << 16) for a, b in raw):
            raise ValueError("Use at most 16 positions in one comparison")
        result = stats.analyze(raw)
        order, sizes = result.order, result.sizes
    if not 1 <= order <= 16:
        raise ValueError("This report covers patterns of 1 to 16 positions")
    lower = stats.depth_floor(order, sizes)
    out = dict(
        source=source,
        order=order,
        sizes=sizes,
        available=total,
        direction=args.direction,
        tests=args.tests,
        cutoff=fmt(cutoff),
        best_by_depth=fmt(min(1, lower * multiplier)),
        first_balanced_depth=stats.balanced_depth(order, tail_cutoff, len(sizes)),
        depth_sufficient=bool(lower <= tail_cutoff),
    )
    if result is None:
        return out
    law = result.distribution
    best = min(1, multiplier * (law.minimum if sign is None else law.endpoint(sign)))
    p = min(
        1,
        multiplier
        * (min(law.tail(1), law.tail(-1)) if sign is None else law.tail(sign)),
    )
    a, b = stats.interval(law)
    out.update(
        possible=result.possible,
        minimum=fmt(best),
        p=fmt(p),
        observed_excess=float(-law.mean_shift),
        log_interval_95=[v if isfinite(v) else None for v in (a, b)],
        status=result.limitation(tail_cutoff, sign),
        passed=bool(p <= cutoff),
    )
    return out


def run(args):
    r = compute(args)
    if args.json:
        print(json.dumps(r, allow_nan=False, sort_keys=True))
        return
    print(
        f"RESOLUTION    {r['order']} positions    {r['tests']} planned comparisons    {r['direction']}"
    )
    print(
        "Complete rows per version   " + "   ".join(f"{x} / {y}" for x, y in r["sizes"])
    )
    if r["available"] is not None:
        print(
            "Before missing calls        "
            + "   ".join(f"{x} / {y}" for x, y in r["available"])
        )
    print("Cutoff                     ", r["cutoff"])
    print("Best p from depth alone    ", r["best_by_depth"])
    print(
        "Minimum balanced depth     ",
        r["first_balanced_depth"],
        "per version per stratum",
    )
    if "status" not in r:
        print(
            "Possible in principle."
            if r["depth_sufficient"]
            else "Even the most favorable counts cannot pass."
        )
    else:
        if r["available"] is not None and any(min(n) == 0 for n in r["sizes"]):
            print("At least one stratum has no comparison on complete rows.")
        print("Possible totals at fixed margins   ", r["possible"])
        print("Best p at these margins            ", r["minimum"])
        print("Observed p                         ", r["p"])
        print(
            "Resolution                         ",
            {
                "too few for any exchange": "Too few complete rows to vary the pattern.",
                "depth below cutoff": "Even ideal counts at this depth cannot pass.",
                "fixed by margins": "The fixed summaries allow just one answer.",
                "margins below cutoff": "Several answers fit, but none can pass.",
                "testable": "Some answers at these margins could pass.",
            }[r["status"]],
        )
        print(
            "Passed the stated cutoff."
            if r["passed"]
            else "The observed counts do not establish a change."
        )
        print(
            "Assumes independent rows and strata. Keep only jointly called molecules."
        )
    print(
        "The depth bound allows ideal patterns. It does not estimate detection power."
    )
