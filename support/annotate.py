"""Add reliability information to SMFNet HDF5 calls, preserving the paper labels.

Reads raw smf_mat/smf_pos or native smfnet.samples v2. This is a serial command.
Precomputed smf_states alone cannot restore the raw observation mask.
"""

from __future__ import annotations

import argparse
import os
from collections import Counter
from contextlib import ExitStack, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from assess import assess, summaries
from dataset import panel
from stability import Rules, coordinates
from vendor import call_states as paper
from verify_upstream import PINS, verify_local


@contextmanager
def block_reader(group, order, chunk):
    # The released reader uses module settings. Limit changes to this
    # standalone invocation, including in the case of a validation error.
    if (
        group not in ("observed", "predicted")
        or order not in ("auto", "reads-by-positions", "positions-by-reads")
        or chunk < 1
    ):
        raise ValueError("Invalid subgroup, matrix order or chunk size")
    prev = paper.SUBGROUP, paper.MATRIX_ORDER, paper.CHUNK_READS
    try:
        paper.SUBGROUP, paper.MATRIX_ORDER, paper.CHUNK_READS = group, order, chunk
        yield paper.blocks
    finally:
        paper.SUBGROUP, paper.MATRIX_ORDER, paper.CHUNK_READS = prev


def index_file(source, subgroup):
    classic = "smf_mat" in source and "smf_pos" in source
    if classic:
        if set(source["smf_mat"]) != set(source["smf_pos"]) or "regions" in source:
            raise ValueError("Unmatched or ambiguous raw region records")
        return {key: None for key in source["smf_mat"]}, "raw"
    if "smf_states" in source:
        raise ValueError("Supply raw observations. Use --states to check an existing label file.")
    if source.attrs.get("schema") != "smfnet.samples" or source.attrs.get("schema_version") != 2:
        raise ValueError("Require the SMFNet raw layout or smfnet.samples v2")
    names = list(source["region_ids"].asstr()[:])
    if (
        len(set(names)) != len(names)
        or len(names) != len(source["regions"])
        or len(names) != source.attrs.get("num_regions")
    ):
        raise ValueError("Sample region count or identifiers disagree")
    lookup = {}
    for i, name in enumerate(names):
        g = source["regions"][f"{i:08d}"]
        if g.attrs.get("region_id") != name or subgroup not in g:
            raise ValueError(f"{name}: missing {subgroup} or mismatched region ID")
        lookup[name] = g
    return lookup, "smfnet.samples"


def audit_positions(record, sites, check_cg):
    """Report omitted sites. Never mutate the grid used by the caller."""
    p = coordinates(sites).astype(int)
    facts = dict(grid="as-listed", omitted_interior=-1)
    omitted = np.empty(0, dtype=int)
    if record is None:
        if check_cg:
            raise ValueError("No DNA in this H5. A sequence audit needs smfnet.samples with DNA.")
        return facts, omitted
    dna = record["dna"]
    if dna.ndim != 1 or (p < 0).any() or (p >= len(dna)).any():
        raise ValueError("Positions must be within the output DNA")
    for k in ("window_start", "model_input_length", "model_output_offset"):
        facts[k] = int(record.attrs[k])
    n = facts["model_output_offset"]
    if n < 0 or n + len(dna) > facts["model_input_length"]:
        raise ValueError("Invalid output offset or length")
    if check_cg:
        x = dna[:]
        if not np.isin(x, [0, 1, 2, 3, -1]).all():
            raise ValueError("Invalid SMFNet DNA encoding")
        seq = "".join("ACGTN"[int(c)] for c in x)
        expect = panel.assay(seq, 0, len(seq))
        inside = p[(p > 0) & (p + 1 < len(seq))]
        if not np.isin(inside, expect).all() or not np.all(x[p] == 1):
            raise ValueError("Listed positions do not follow the CpG/GpC output convention")
        omitted = np.setdiff1d(expect, p)
        facts.update(
            omitted_interior=int(((omitted > 0) & (omitted + 1 < len(seq))).sum()),
            omitted_known=len(omitted),
            unknown_bases=seq.count("N"),
        )
    return facts, omitted


def check_prior(states, names, rules):
    if states is None:
        return
    if not all(k in states and set(states[k]) == set(names) for k in ("smf_states", "smf_pos")):
        raise ValueError("Precalled regions disagree with raw input")
    for k, value in settings(rules).items():
        if states.attrs.get(k) != value:
            raise ValueError(f"Precalled file uses different {k}")


def settings(rules):
    return dict(
        oc_threshold=rules.cutoff,
        oc_border=rules.border,
        ac_threshold=rules.accessible_cutoff,
        ac_border=rules.accessible_border,
        matrix_order="reads_by_positions",
    )


def allocate(root, key, shape, dtype):
    options = dict(compression="gzip", compression_opts=1, shuffle=True) if all(shape) else {}
    return root.create_dataset(key, shape=shape, dtype=dtype, **options)


def write_annotation(source, out, states, subgroup, rules, order, chunk, check_cg):
    names, layout = index_file(source, subgroup)
    if not names or any("/" in n or n in ("", ".", "..") for n in names):
        raise ValueError("Require nonempty simple region IDs")
    if layout == "smfnet.samples" and order == "positions-by-reads":
        raise ValueError("SMFNet v2 stores reads by positions")
    if layout == "smfnet.samples":
        order = "reads-by-positions"
    if check_cg and source.attrs.get("assay_type", "cg_gc_accessibility") != "cg_gc_accessibility":
        raise ValueError("Sequence audit is only for the two-enzyme assay")
    check_prior(states, names, rules)
    out.attrs.update(
        **settings(rules),
        source_schema=layout,
        source_group=subgroup if layout != "raw" else "smf_mat",
        paper_revision=PINS["SMFNet_paper_analysis_code"],
        support_schema=1,
        checked_states=states is not None,
        possible_bits="1 raw zero, 2 trimmed protected, 4 short, 8 long. 0 unavailable.",
        moving_bits="4 short, 8 long. 0 no directly protected internal anchor.",
    )
    for name in ("smf_states", "smf_pos", "support"):
        out.create_group(name)
    counts = Counter()
    with block_reader(subgroup, order, chunk) as blocks:
        for name, shape, sites, ids, start, matrix in blocks(source):
            if start == 0:
                counts["regions"] += 1
                facts, omitted = audit_positions(names[name], sites, check_cg)
                if states is not None and (
                    states["smf_states"][name].shape != shape
                    or not np.array_equal(states["smf_pos"][name][:], sites)
                ):
                    raise ValueError(f"{name}: precalled grid or shape mismatch")
                if ids is not None:
                    if ids.shape != (shape[0],):
                        raise ValueError("Read IDs do not match the raw row count")
                    read_id = out.require_group("read_id")
                    read_id.create_dataset(name, data=ids[:], dtype=ids.dtype)
                out["smf_pos"].create_dataset(name, data=sites)
                allocate(out["smf_states"], name, shape, "i1")
                g = out["support"].create_group(name)
                g.attrs.update(**facts)
                if check_cg:
                    g.create_dataset("omitted", data=omitted)
                    counts["omitted"] += len(omitted)
                for key, dtype in (
                    ("raw", "i1"),
                    ("possible", "u1"),
                    ("moving", "u1"),
                    ("fixed", "?"),
                    ("both", "?"),
                    ("minimum", "i8"),
                    ("maximum", "i8"),
                ):
                    allocate(g, key, shape, dtype)
                allocate(g, "enough", (shape[0],), "?")
            q = assess(matrix, sites, rules)
            sl = slice(start, start + len(matrix))
            if states is not None and not np.array_equal(states["smf_states"][name][sl], q.labels):
                raise ValueError(f"{name}: precalled labels do not match this row block")
            out["smf_states"][name][sl] = q.labels
            for key, value in (
                ("raw", q.raw),
                ("possible", q.possible),
                ("moving", q.moving),
                ("fixed", q.supported),
                ("both", q.robust),
                ("enough", q.enough),
                ("minimum", q.minimum),
                ("maximum", q.maximum),
            ):
                g[key][sl] = value
            counts.update(rows=len(matrix), below_three=int((~q.enough).sum()))
            for t in summaries(q):
                for k in ("spans", "stable_spans", "over_missing"):
                    counts[t["size"] + "_" + k] += int(t[k])
    out.attrs.update(**counts)
    return dict(counts)


def annotate(
    source_path,
    target,
    *,
    subgroup="predicted",
    states_path=None,
    rules=Rules(),
    order="auto",
    chunk=512,
    check_cg=False,
):
    import h5py

    verify_local()
    target = Path(target)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Choose a new destination. Already exists: {target}")
    with TemporaryDirectory(dir=target.parent) as folder:
        tmp = Path(folder) / "result.h5"
        with ExitStack() as stack:
            raw = stack.enter_context(h5py.File(source_path, "r"))
            existing = stack.enter_context(h5py.File(states_path, "r")) if states_path else None
            out = stack.enter_context(h5py.File(tmp, "w"))
            result = write_annotation(raw, out, existing, subgroup, rules, order, chunk, check_cg)
        # Atomic publication, no overwrite, same filesystem.
        os.link(tmp, target)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--states", type=Path, help="Check a matching state HDF5 from the paper")
    cli.add_argument("--group", choices=("predicted", "observed"), default="predicted")
    cli.add_argument(
        "--order", choices=("auto", "reads-by-positions", "positions-by-reads"), default="auto"
    )
    cli.add_argument(
        "--audit-cg", action="store_true", help="Check listed sites against v2 two-enzyme DNA"
    )
    cli.add_argument("--chunk", type=int, default=512)
    cli.add_argument("--cutoff", type=float, default=70.0)
    cli.add_argument("--border", type=float, default=50.0)
    args = cli.parse_args()
    try:
        counts = annotate(
            args.raw,
            args.output,
            subgroup=args.group,
            states_path=args.states,
            rules=Rules(args.cutoff, args.border),
            order=args.order,
            chunk=args.chunk,
            check_cg=args.audit_cg,
        )
    except (OSError, KeyError, ValueError, ImportError) as e:
        cli.error(str(e))
    print("Checked only the listed positions. Unknown values remain unknown.")
    if args.audit_cg:
        print(f"Known eligible sites left out of the file's grids: {counts['omitted']}")
    for kind in ("short", "long"):
        print(
            f"{kind.capitalize()} stretches keeping their size at every recorded point   "
            f"{counts[kind + '_stable_spans']} / {counts[kind + '_spans']}"
        )
    print(f"Saved {counts['rows']} rows from {counts['regions']} regions in {args.output}")


if __name__ == "__main__":
    main()
