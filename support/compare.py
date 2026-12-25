"""Export all size and conditional link intervals for aligned series of raw calls.
This descriptive command has no paired-seed assumption or hit threshold.
"""

from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from annotate import audit_positions, index_file
from assess import assess, frequencies
from dataset import panel
from links import Grid, bounds_from_counts
from stability import NAMES, SIZE_BITS, Rules, calls, coordinates
from verify_upstream import verify_local


@dataclass
class Record:
    window: str
    version: str
    source: str
    region: str
    dna: str
    p: np.ndarray
    matrix: np.ndarray
    omitted: int = 0
    origin: int = 0
    offset: int = 0


def series(path, group, mapping):
    """One WT plus its alternatives. Never join records by row order."""
    if group not in ("observed", "predicted"):
        raise ValueError("Choose either observed or predicted")
    if path.suffix.lower() not in (".h5", ".hdf5"):
        if mapping:
            raise ValueError("Mapping is only for native sample HDF5")
        for w in panel.load(path):

            def row(s):
                x = s.model if group == "predicted" else s.observed
                return Record(w.name, s.name, group, s.name, s.dna, s.sites, x)

            for k, s in w.samples.items():
                if k != "WT":
                    yield row(w.ref), row(s)
        return
    import h5py

    if mapping is None:
        raise ValueError("Native sample comparisons require --map with window, version, region_id")
    ids = defaultdict(dict)
    matched = set()
    with mapping.open(newline="", encoding="utf8") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != ["window", "version", "region_id"]:
            raise ValueError("Need the header window<TAB>version<TAB>region_id")
        for row in rows:
            if None in row or not all(v and v.strip() == v for v in row.values()):
                raise ValueError("Empty, ambiguous or malformed mapping row")
            w, k, id_ = row.values()
            if k in ids[w] or id_ in matched:
                raise ValueError("Duplicate mapping of a sample")
            matched.add(id_)
            ids[w][k] = id_
    with h5py.File(path) as f:
        by_id, layout = index_file(f, group)
        if (
            layout != "smfnet.samples"
            or f.attrs.get("assay_type", "cg_gc_accessibility") != "cg_gc_accessibility"
        ):
            raise ValueError("Use two-enzyme smfnet.samples v2 or Atlas JSON")
        if set(by_id) != matched:
            raise ValueError("Mapping must cover the file's region IDs exactly")

        def fetch(w, k):
            name = ids[w][k]
            rec = by_id[name]
            p = coordinates(rec[group]["positions"][:]).astype(int)
            facts, omitted = audit_positions(rec, p, True)
            dna = "".join("ACGTN"[int(x)] for x in rec["dna"][:])
            return Record(
                w,
                k,
                group,
                name,
                dna,
                p,
                calls(rec[group]["smf"][:], len(p)),
                len(omitted),
                facts["window_start"],
                facts["model_output_offset"],
            )

        for w, names in ids.items():
            if "WT" not in names or len(names) < 2:
                raise ValueError(f"{w}: require WT and at least one alternative")
            ref = fetch(w, "WT")
            for k in names:
                if k != "WT":
                    yield ref, fetch(w, k)


def align(ref, alt, project):
    """Only explicit projection may drop nonshared positions from the caller."""
    p = np.intersect1d(ref.p, alt.p, assume_unique=True)
    diff = not np.array_equal(ref.p, alt.p)
    status = "matched"
    if ref.source != alt.source or ref.window != alt.window or ref.version != "WT":
        raise ValueError("Cannot mix sources or windows")
    if len(ref.dna) != len(alt.dna) or (ref.origin, ref.offset) != (alt.origin, alt.offset):
        status = "different_coordinates"
    elif "N" in ref.dna or "N" in alt.dna:
        status = "unknown_DNA"
    elif not len(ref.matrix) or not len(alt.matrix):
        status = "no_rows"
    elif len(p) < 3:
        status = "fewer_than_three_shared"
    elif diff or ref.omitted or alt.omitted:
        status = "projected" if project else ("grid_changed" if diff else "omitted_positions")
    info = dict(
        window=ref.window,
        version=alt.version,
        source=ref.source,
        wt_id=ref.region,
        alt_id=alt.region,
        status=status,
        wt_rows=len(ref.matrix),
        alt_rows=len(alt.matrix),
        wt_sites=len(ref.p),
        alt_sites=len(alt.p),
        wt_omitted=ref.omitted,
        alt_omitted=alt.omitted,
        common_sites=len(p),
        only_wt=panel.pack(np.setdiff1d(ref.p, p)),
        only_alt=panel.pack(np.setdiff1d(alt.p, p)),
        wt_origin=ref.origin,
        alt_origin=alt.origin,
        wt_offset=ref.offset,
        alt_offset=alt.offset,
    )
    if status not in ("matched", "projected"):
        return info, None

    def pick(r):
        return r.matrix[:, np.searchsorted(r.p, p)]

    return info, (p, pick(ref), pick(alt))


def pair_stats(grid, i, j):
    for c in zip(*grid.at(i, j).counts(), strict=True):
        b = bounds_from_counts(*c)
        yield b["low"], b["high"], b["both_min"], b["both_max"]


def events(a, b, grid, info, rules, guard):
    p, x, y = grid
    ref = assess(x, p, rules)
    alt = assess(y, p, rules)

    # Retain all focal sites. Flag context changes and clipped contexts.
    def tag(j):
        left_edge, right_edge = int(j) - guard, int(j) + guard + 1
        if left_edge < 0 or right_edge > len(a.dna):
            return "clipped"
        return "same" if a.dna[left_edge:right_edge] == b.dna[left_edge:right_edge] else "changed"

    context = [tag(k) for k in p]

    def emit(kind, i, j, wt, variant):
        u, v, lo, hi = wt
        q, t, ml, mh = variant
        lower = upper = None
        mark = "no_parent"
        if u is not None and q is not None:
            lower = q - v
            upper = t - u
            mark = (
                "increase"
                if lower > 0
                else (
                    "decrease" if upper < 0 else ("equal" if lower == upper == 0 else "unresolved")
                )
            )
        return dict(
            window=a.window,
            version=b.version,
            source=a.source,
            grid=info["status"],
            event=kind,
            left=p[i],
            right=p[j] if j is not None else None,
            context_left=context[i],
            context_right=context[j] if j is not None else None,
            wt_low=u,
            wt_high=v,
            alt_low=q,
            alt_high=t,
            delta_low=lower,
            delta_high=upper,
            wt_parent_min=lo,
            wt_parent_max=hi,
            alt_parent_min=ml,
            alt_parent_max=mh,
            conclusion=mark,
        )

    for bit in SIZE_BITS:

        def counts(q):
            lo, hi = frequencies(q.possible, bit)
            n = len(q.raw)
            return [(int(r) / n, int(s) / n, n, n) for r, s in zip(lo, hi, strict=True)]

        for i, (wt, variant) in enumerate(zip(counts(ref), counts(alt), strict=True)):
            yield emit(NAMES[bit], i, None, wt, variant)
    gr = [Grid(z.raw, p, rules, z.possible) for z in (ref, alt)]
    block = max(1, min(1024, 250000 // max(len(x), len(y))))
    for left in range(len(p) - 1):
        for start in range(left + 1, len(p), block):
            j = np.arange(start, min(len(p), start + block))
            i = np.full_like(j, left)
            pairs = [pair_stats(g, i, j) for g in gr]
            for k, u, v in zip(j, *pairs, strict=True):
                yield emit("one_given_both_long", left, k, u, v)


def compare(path, out, group, *, mapping=None, project=False, rules=Rules(), guard=5):
    verify_local()
    if guard < 0 or rules.cutoff < rules.border:
        raise ValueError("Need nonnegative guard and cutoff >= border")
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"Choose a new output directory. Already exists: {out}")
    summaries = []

    def stream():
        for a, b in series(path, group, mapping):
            info, grid = align(a, b, project)
            info.update(
                cutoff=rules.cutoff,
                border=rules.border,
                guard=guard,
                positions_checked=0,
                links_checked=0,
            )
            if grid is not None:
                for t in events(a, b, grid, info, rules, guard):
                    if t["event"] == "one_given_both_long":
                        info["links_checked"] += 1
                    elif t["event"] == "short":
                        info["positions_checked"] += 1
                    yield t
            summaries.append(info)
        if not summaries:
            raise ValueError("No variants in the source")

    with TemporaryDirectory(dir=out.parent) as tmp:
        target = Path(tmp) / "data"
        cols = (
            "window",
            "version",
            "source",
            "grid",
            "event",
            "left",
            "right",
            "context_left",
            "context_right",
            "wt_low",
            "wt_high",
            "alt_low",
            "alt_high",
            "delta_low",
            "delta_high",
            "wt_parent_min",
            "wt_parent_max",
            "alt_parent_min",
            "alt_parent_max",
            "conclusion",
        )
        panel.save(target / "edges.csv.gz", stream(), cols)
        panel.save(target / "comparisons.csv", summaries)
        out.mkdir()
        for f in target.iterdir():
            os.replace(f, out / f.name)
    return summaries


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--source", choices=("observed", "predicted"), required=True)
    cli.add_argument("--map", type=Path)
    cli.add_argument(
        "--project",
        action="store_true",
        help="Opt into re-calling both alleles on their shared grid",
    )
    cli.add_argument("--cutoff", type=float, default=70)
    cli.add_argument("--border", type=float, default=50)
    cli.add_argument("--guard", type=int, default=5)
    args = cli.parse_args()
    try:
        result = compare(
            args.input,
            args.output,
            args.source,
            mapping=args.map,
            project=args.project,
            rules=Rules(args.cutoff, args.border),
            guard=args.guard,
        )
    except (ValueError, FileNotFoundError, FileExistsError, KeyError, ImportError, OSError) as exc:
        cli.error(str(exc))
    print(
        f"{sum(t['positions_checked'] > 0 for t in result)} / {len(result)} comparisons evaluated."
    )
    for t in result:
        if t["status"] != "matched":
            print(t["window"], t["version"], t["status"])
    print("Read comparisons.csv for grid exclusions and edges.csv.gz for all intervals.")
    print("Bounds concern missing calls on these rows. They exclude sampling and model error.")


if __name__ == "__main__":
    main()
