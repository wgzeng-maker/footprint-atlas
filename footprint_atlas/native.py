"""Cross-check native sample identities before reading any matrices."""

from collections import defaultdict
import csv


def index_file(source, subgroup):
    if (
        source.attrs.get("schema") != "smfnet.samples"
        or source.attrs.get("schema_version") != 2
    ):
        raise ValueError("Supply smfnet.samples v2 with per-molecule calls")
    if (
        "regions" not in source
        or "region_ids" not in source
        or source["region_ids"].ndim != 1
    ):
        raise ValueError("Expect a v2 region index and records")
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
        if g.attrs.get("region_id") != name or (
            subgroup == "predicted" and subgroup not in g
        ):
            raise ValueError(f"{name}: missing {subgroup} or mismatched region ID")
        lookup[name] = g
    return lookup, "smfnet.samples"


def mapping(mapping):
    if mapping is None:
        raise ValueError(
            "Native sample comparisons require --map with window, version, region_id"
        )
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
    return ids, matched


def read(path, map_path, mode):
    """The output DNA, not the input flank, sets the coordinate coverage."""
    from .core import check
    from .data import Block, fingerprint
    import numpy as np

    try:
        import h5py
    except ImportError as err:
        raise ValueError("Install the hdf5 extra to read SMFNet samples") from err
    names, expected = mapping(map_path)
    with h5py.File(path, "r") as f:
        assay_type = f.attrs.get("assay_type", "cg_gc_accessibility")
        check(
            assay_type in ("cg_gc_accessibility", "fiberseq_m6a", "gch_accessibility"),
            "Unknown v2 assay",
        )
        kinds = (
            ("predicted", "observed")
            if mode == "both"
            else (("observed",) if mode == "measured" else ("predicted",))
        )
        for kind in kinds:
            by_id, layout = index_file(f, kind)
            check(
                layout == "smfnet.samples" and expected == set(by_id),
                "Map must match every v2 region exactly once",
            )
        for name, samples in names.items():
            check(
                "WT" in samples and len(samples) > 1,
                "Need WT and alternatives in each window",
            )
            sequences, positions, models, observed = {}, {}, {}, {}
            origins = set()
            uncertain = set()
            for tag, ident in samples.items():
                record = by_id[ident]
                attrs = [
                    record.attrs[field]
                    for field in (
                        "window_start",
                        "model_input_length",
                        "model_output_offset",
                    )
                ]
                check(
                    all(isinstance(z, (int, np.integer)) for z in attrs),
                    "Invalid coordinates in v2 file",
                )
                origin, length, offset = map(int, attrs)
                codes = record["dna"][:]
                check(
                    codes.ndim == 1
                    and len(codes) > 0
                    and codes.dtype.kind in "iu"
                    and np.isin(codes, [0, 1, 2, 3]).all(),
                    "Require unambiguous output DNA",
                )
                check(
                    0 <= offset and offset + len(codes) <= length <= 2**31 - 1,
                    "Invalid output offset or length",
                )
                origins.add((origin, length, offset, len(codes)))
                dna = "".join("ACGT"[c] for c in codes)
                sequences[tag] = dna
                if assay_type == "fiberseq_m6a":
                    grid = np.flatnonzero(np.isin(codes, [0, 3]))
                    edge = []
                elif assay_type == "gch_accessibility":
                    # Upstream get_valid_mask excludes CpG overlap on BOTH
                    # strands. Keep only DGCH, where D excludes C and H excludes G.
                    valid, edge = [], []
                    for i, base in enumerate(dna):
                        if base != "C":
                            continue
                        if (
                            (i >= 2 and dna[i - 2] == "C")
                            or (i >= 1 and dna[i - 1] != "G")
                            or (i + 1 < len(dna) and dna[i + 1] == "G")
                        ):
                            continue
                        (valid if i >= 2 and i + 1 < len(dna) else edge).append(i)
                    grid = np.asarray(valid, dtype=int)
                else:
                    from .core import assay

                    grid = assay(dna, 0, len(codes))
                    edge = [
                        i
                        for i in {0, len(codes) - 1}
                        if dna[i] == "C" and i not in grid
                    ]
                inputs = {}
                for kind in kinds:
                    if kind == "observed" and kind not in record:
                        inputs[kind] = (np.empty(0, int), np.empty((0, 0), np.int8))
                        continue
                    rec = record[kind]
                    p = rec["positions"][:]
                    raw = rec["smf"][:]
                    check(
                        p.ndim == 1
                        and p.dtype.kind in "iu"
                        and np.all(p < len(dna))
                        and (p >= 0).all()
                        and (np.diff(p.astype(int)) > 0).all(),
                        "Invalid v2 positions",
                    )
                    check(
                        raw.ndim == 2
                        and raw.shape[1] == len(p)
                        and raw.dtype.kind in "iuf"
                        and np.isin(raw, [-1, 0, 1]).all(),
                        "Invalid v2 SMF values",
                    )
                    check(
                        np.isin(p, np.r_[grid, edge]).all(),
                        "Assay and supplied sites disagree",
                    )
                    inputs[kind] = (p.astype(int), raw)
                # Explicitly retain a reported edge site even if its neighbor is absent.
                listed = np.unique(np.concatenate([p for p, _ in inputs.values()]))
                extra = np.intersect1d(listed, edge).astype(int)
                uncertain.update(offset + int(i) for i in edge)
                grid = np.union1d(grid, extra).astype(int)
                positions[tag] = grid + offset
                for kind, (p, raw) in inputs.items():
                    arr = np.full((len(raw), len(grid)), -1, dtype=np.int8)
                    arr[:, np.searchsorted(grid, p)] = raw
                    (models if kind == "predicted" else observed)[tag] = arr
            check(
                len(origins) == 1,
                "Aligned versions need identical output lengths and origins",
            )
            edits = {
                t: tuple(
                    offset + i
                    for i, (a, b) in enumerate(zip(sequences["WT"], s, strict=True))
                    if a != b
                )
                for t, s in sequences.items()
                if t != "WT"
            }
            yield Block(
                name,
                offset,
                offset + len(dna),
                positions,
                models,
                observed,
                edits,
                "SMFNet v2 · " + assay_type,
                fingerprint([assay_type, sequences, sorted(origins)]),
                tuple(sorted(uncertain)),
                alleles={
                    t: tuple((p, sequences[t][p - offset]) for p in ps)
                    for t, ps in edits.items()
                },
                comparison_hashes={
                    t: fingerprint([assay_type, sequences["WT"], sequences[t]])
                    for t in edits
                },
            )
