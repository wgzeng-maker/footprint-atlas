"""All pairs of measured sites in one region. No inference runs. No silent filtering."""

from __future__ import annotations

import argparse
import csv
import heapq
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from project import Rules, coordinates, expand, panel, pinned
from readout import SiteIndex, scan
from records import DATA, read


@dataclass
class Source:
    region: str
    kind: str
    p: np.ndarray
    x: np.ndarray
    grid: str


def demo(group, region):
    for w in read(DATA / (group + ".bin.gz")):
        if w.key == region:
            return Source(region, "observed_" + group, w.p, w.x, "central_union")
    raise ValueError(
        "Region is not among the retained "
        + group
        + " records. See reliability/inputs/"
        + group
        + ".csv"
    )


def hdf(path, region, group="observed", axis="auto", audit=False):
    import h5py
    from annotate import audit_positions, block_reader, index_file

    parts = []
    with h5py.File(path, "r") as f:
        tables, layout = index_file(f, group)
        if region not in tables:
            raise ValueError("Unknown region ID")
        if layout == "smfnet.samples":
            if axis == "positions-by-reads":
                raise ValueError("v2 files use reads by positions")
            axis = "reads-by-positions"
        if audit and f.attrs.get("assay_type", "cg_gc_accessibility") != "cg_gc_accessibility":
            raise ValueError("Expansion is for two-enzyme data only")
        grid = "listed"
        with block_reader(group, axis, 512) as blocks:
            for key, shape, sites, _, start, raw in blocks(f):
                if key != region:
                    continue
                if start == 0:
                    p = coordinates(sites).astype(int)
                    total = shape[0]
                parts.append(raw)
                if start + len(raw) == shape[0]:
                    break
        if not parts:
            raise ValueError("Requested region was not loaded")
        x = np.concatenate(parts, axis=0)
        if len(x) != total:
            raise ValueError("Incomplete HDF5 read")
        facts, extra = audit_positions(tables[region], p, audit)
        if audit:
            union = np.union1d(p, extra)
            x = expand(x, p, union)
            p = union
            grid = f"v2_known_union_plus_{len(extra)}_unknowns_N_{facts['unknown_bases']}"
        kind = group if layout == "smfnet.samples" else "raw_smf_mat"
        return Source(region, kind, p, x, grid)


def percent(q):
    return "   --" if q is None else f"{q * 100:5.1f}"


def plot(rows, total, adjacent, source, rules, simple, direct, alert, order):
    if not total:
        raise ValueError("No pairs in the requested distance or interior range")
    print(f"{source.region}   {source.kind}   {source.grid}")
    print(f"{len(source.x):,} rows   {len(source.p)} sites   {rules.cutoff:g} bp long threshold")
    noun = "link" if total == 1 else "links"
    print(f"Scanned {total:,} {noun}. Pairs without interior assay positions = {adjacent:,}.")
    if total > len(rows):
        reason = "deferred claims" if order == "held" else "separations depending on a single site"
        print(f"Showing {len(rows)} ranked by {reason}, favoring pairs with interior sites.")
    print()
    print(
        "  Left  Right  Gap    Proposed  Checked  Held   Joined %"
        + ("" if simple else "     Possible %")
    )
    for r in rows:
        offered = r["proposed_join"] + r["proposed_split"]
        held = r["held_for_review"]
        warn = "!" if r["gap_warning"] else " "
        line = (
            f"{r['left']:6d}--{r['right']:5d} {r['longest_gap_bp']:4d}{warn}{offered:10d}"
            f"{offered - held:9d}{held:6d}     {percent(r['proposed_fraction'])}"
        )
        if not simple:
            line += "   " + percent(r["low"]) + " to " + percent(r["high"])
            if r["may_be_empty"]:
                line += " *"
        print(line)
        if (order == "breaks" or total == 1) and r["top_break_site"] is not None:
            print(
                f"     {r['one_break']} of {r['bracketed_split']} fully bracketed splits have a single break."
            )
            noun = "row" if r["top_break_count"] == 1 else "rows"
            print(
                f"     Most frequent sole break at {r['top_break_site']} on {r['top_break_count']} {noun}."
            )
    print("\nGap is the longest stretch in bases without a listed site between the anchors.")
    print(f"! marks a gap that could hide a {alert}-base interruption.")
    print("Checked = the proposed link survived every fill of the missing readings.")
    print("Held = more than one outcome is possible. Joined % uses all proposals.")
    if not simple:
        cohort = "only rows with both endpoint marks protected" if direct else "all rows"
        print(f"Possible % uses {cohort}, conditional on both labels being long.")
        print("* The qualifying group can be empty. -- means undefined.")
    print("Continuity is assessed only on the grid. A gap can hide a physical break.")


def inspect(source, args):
    rules = Rules(cutoff=args.cutoff, border=args.border)
    displayed = []
    rows = adjacent = 0
    writer = None
    stream = None
    atlas = SiteIndex()
    for output in (args.sites, args.csv):
        if output and (output.exists() or not output.parent.is_dir()):
            raise FileExistsError(f"Choose a new file in an existing directory for {output}")
    try:
        for d in scan(
            source.x,
            source.p,
            rules,
            pair=args.pair,
            lo=args.min_span,
            hi=args.max_span,
            inside=args.interior,
            visible=args.direct,
            proposals_only=args.fast,
            site_index=atlas,
            alert_gap=args.alert_gap,
        ):
            rows += 1
            adjacent += int(d["interior"] == 0)
            if args.csv:
                if writer is None:
                    stream = args.csv.open("x", encoding="utf-8", newline="")
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(["region", "source", "grid", "cutoff", "border", *d.keys()])
                writer.writerow(
                    [
                        source.region,
                        source.kind,
                        source.grid,
                        rules.cutoff,
                        rules.border,
                        *map(panel.number, d.values()),
                    ]
                )
            field = "held_for_review" if args.rank == "held" else "one_break"
            rank = (int(d["interior"] > 0), int(d[field]), -d["left"], -d["right"])
            if len(displayed) < args.show:
                heapq.heappush(displayed, (rank, d))
            elif rank > displayed[0][0]:
                heapq.heapreplace(displayed, (rank, d))
    finally:
        if stream:
            stream.close()
    plot(
        [r[1] for r in sorted(displayed, reverse=True)],
        rows,
        adjacent,
        source,
        rules,
        args.fast,
        args.direct,
        args.alert_gap,
        args.rank,
    )
    site_rows = list(atlas.rows())
    if args.rank == "breaks" and not args.pair:
        top = [r for r in site_rows if r["reads_with_single_break"] > 0]
        if top:
            print("\nSite    Distinct rows    Pair occurrences    Gap if omitted")
            for r in sorted(top, key=lambda row: -row["reads_with_single_break"])[: args.show]:
                print(
                    f"{r['site']:4d}   {r['reads_with_single_break']:14d}   {r['pair_occurrences']:17d}   {r['gap_if_removed']:14d}"
                )
            print("Each site counts once per row, even if it separates many pairs.")
    if args.sites:
        with args.sites.open("x", encoding="utf-8", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(["region", "source", "grid", "cutoff", "border", *site_rows[0]])
            for d in site_rows:
                out.writerow(
                    [
                        source.region,
                        source.kind,
                        source.grid,
                        rules.cutoff,
                        rules.border,
                        *d.values(),
                    ]
                )
        print(f"All {len(site_rows):,} site counts saved to {args.sites}")
    if args.csv:
        print(f"All {rows:,} links saved to {args.csv}")


def parse(args=None):
    cli = argparse.ArgumentParser(description=__doc__)
    g = cli.add_mutually_exclusive_group()
    g.add_argument("--archive", choices=("active", "background"), default="active")
    g.add_argument("--h5", type=Path, help="Use one region of a raw or smfnet.samples v2 file")
    g.add_argument("--npz", type=Path, help="Use arrays 'p' for site coordinates and 'x' for calls")
    cli.add_argument("--region", help="Original region identifier, required for HDF5")
    cli.add_argument(
        "--group", choices=("observed", "predicted"), default="observed", help="For v2 HDF5"
    )
    cli.add_argument(
        "--axis", choices=("auto", "reads-by-positions", "positions-by-reads"), default="auto"
    )
    cli.add_argument(
        "--expand-cg",
        action="store_true",
        help="Use known GpC/CpG sites in v2 output DNA. Retain added cells as unknown.",
    )
    cli.add_argument(
        "--pair",
        type=int,
        nargs=2,
        metavar=("LEFT", "RIGHT"),
        help="Single pair by listed coordinates",
    )
    cli.add_argument("--min-span", type=int, default=1)
    cli.add_argument("--max-span", type=int)
    cli.add_argument(
        "--interior", type=int, default=0, help="Minimum number of grid sites inside the pair"
    )
    cli.add_argument("--cutoff", type=float, default=70)
    cli.add_argument("--border", type=float, default=50)
    flag = cli.add_mutually_exclusive_group()
    flag.add_argument(
        "--direct",
        action="store_true",
        help="Bound proportions for rows with two measured protected marks",
    )
    flag.add_argument(
        "--fast", action="store_true", help="Only audit the proposals with the extra zero pass"
    )
    cli.add_argument("--show", type=int, default=8)
    cli.add_argument("--csv", type=Path, help="New file to receive every scanned pair")
    cli.add_argument("--sites", type=Path, help="New file for the distinct row counts at each site")
    cli.add_argument(
        "--rank",
        choices=("held", "breaks"),
        default="held",
        help="Rank the display by deferred calls or single-site separations",
    )
    cli.add_argument(
        "--alert-gap",
        type=int,
        default=15,
        help="Warn for gaps at least this many bases wide. No effect on results.",
    )
    a = cli.parse_args(args)
    if a.show < 1:
        cli.error("Show must be positive")
    if a.sites and a.csv and a.sites.resolve() == a.csv.resolve():
        cli.error("Choose different site and pair outputs")
    if a.pair and (a.min_span != 1 or a.max_span is not None or a.interior):
        cli.error("Select one pair or a range, not both")
    if a.h5 and not a.region:
        cli.error("Specify --region for an HDF5 file")
    if not a.h5 and (a.expand_cg or a.group != "observed" or a.axis != "auto"):
        cli.error("HDF5-specific option requires --h5")
    if a.archive == "background" and not a.region:
        cli.error("Specify --region for the background archive")
    return a


def main(argv=None):
    args = parse(argv)
    pinned()
    if args.h5:
        s = hdf(args.h5, args.region, args.group, args.axis, args.expand_cg)
        if s.kind == "raw_smf_mat" and args.group == "predicted":
            raise ValueError("Classic files contain one matrix. --group predicted is only for v2")
    elif args.npz:
        with np.load(args.npz, allow_pickle=False) as f:
            s = Source(args.region or args.npz.name, "supplied_data", f["p"], f["x"], "listed")
    else:
        s = demo(args.archive, args.region or "chr12:105086496-105088610")
    inspect(s, args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, ImportError) as err:
        raise SystemExit(str(err))
