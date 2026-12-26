"""Adapter boundaries. Every position has a DNA coordinate and a call status."""

from dataclasses import dataclass, field
import hashlib
import json

import numpy as np

from .core import NAME, archived, check, demo, from_json, load, unique


@dataclass
class Block:
    name: str
    start: int
    stop: int
    positions: dict
    predictions: dict
    measured: dict
    edits: dict
    label: str
    sequence_hash: str
    # Native v2 stores output DNA only. Border calls whose eligibility cannot
    # be verified are inventoried separately and masked for comparison.
    uncertain: tuple = ()
    regions: dict = field(default_factory=dict)
    archive_original: bool = False
    # Match multibase alternatives by the actual substitutions. Never export
    # the sequence or infer the alternate allele from an external sample ID.
    alleles: dict = field(default_factory=dict, repr=False)
    # A window can have a different *set* of versions in another replicate.
    # Match only the two sequences used by a given measured comparison.
    comparison_hashes: dict = field(default_factory=dict, repr=False)

    @property
    def changes(self):
        return sorted(set().union(*self.edits.values()))

    @property
    def center(self):
        return (min(self.changes) + max(self.changes)) // 2

    def key(self, tag):
        return self.name + "-" + tag


def fingerprint(strings):
    """No raw DNA, inputs, filenames or read identifiers enter the report."""
    return hashlib.sha256(
        json.dumps(strings, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def from_records(doc, label):
    for r in from_json(doc):
        edits = {t: tuple(map(int, r.edits(t))) for t in r.samples if t != "WT"}
        yield Block(
            r.name,
            r.lo,
            r.hi,
            {t: s.sites for t, s in r.samples.items()},
            {t: s.model for t, s in r.samples.items()},
            {t: s.observed for t, s in r.samples.items()},
            edits,
            label,
            fingerprint({t: s.dna for t, s in r.samples.items()}),
            alleles={
                t: tuple((p, r.samples[t].dna[p]) for p in ps)
                for t, ps in edits.items()
            },
            comparison_hashes={
                t: fingerprint([r.samples["WT"].dna, r.samples[t].dna]) for t in edits
            },
        )


def files(source, path=None, mapping=None, mode="predicted"):
    if source == "archive":
        check(
            mode == "predicted",
            "The archive includes measurements only on unedited DNA. Use --source predicted.",
        )
        from .reference import archive

        versions = load()
        originals = archive(versions)
        for w in archived(versions):
            yield Block(
                w.name,
                w.start,
                w.stop,
                w.positions,
                w.draws,
                {"WT": originals[w.name]},
                w.edited,
                "Saved mouse SMFNet predictions",
                "archived-grid-v1",
                archive_original=True,
            )
    elif source == "demo":
        check(mode == "predicted", "The demo contains synthetic predictions only")
        yield from from_records(demo(), "Synthetic software example")
    elif source == "native":
        from .native import read

        yield from read(path, mapping, mode)
    elif source == "json":
        doc = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
        yield from from_records(doc, "Supplied aligned calls")
    else:
        raise ValueError("Unknown panel source")


def checked(blocks, mode):
    names = set()
    keys = set()
    result = []
    for w in blocks:
        check(
            NAME.fullmatch(w.name) and w.name.lower() not in names,
            "Invalid or repeated window name",
        )
        names.add(w.name.lower())
        check(
            w.edits and 0 <= w.start < w.stop,
            "Need an interval and an alternative to WT",
        )
        check(set(w.positions) == set(w.edits) | {"WT"}, "Inconsistent set of versions")
        for tag in w.positions:
            check(
                NAME.fullmatch(tag) and (tag == "WT" or tag.lower() != "wt"),
                "Invalid or ambiguous version label",
            )
            check(
                len(w.key(tag)) <= 180,
                "Combined window and version labels exceed 180 characters",
            )
            p = w.positions[tag]
            check(
                (np.diff(p) > 0).all() and (p >= w.start).all() and (p < w.stop).all(),
                "Positions outside interval or unordered",
            )
            for records, kind in (
                (w.predictions, "predicted"),
                (w.measured, "measured"),
            ):
                if mode in (kind, "both"):
                    check(
                        tag in records
                        and records[tag].ndim == 2
                        and records[tag].shape[1] == len(p),
                        f"Missing or misaligned {kind} calls at {w.key(tag)}",
                    )
                    # Declaring a source forbids falling back to a different one.
                    check(np.isin(records[tag], [-1, 0, 1]).all(), "Invalid mark")
            if tag != "WT":
                check(
                    w.edits[tag],
                    f"{w.key(tag)} has no substitution in the supplied DNA",
                )
                key = w.key(tag).lower()
                check(key not in keys, "Duplicate edit identifier (case insensitive)")
                keys.add(key)
        result.append(w)
    check(result, "Empty panel")
    for kind, attr in (("predicted", "predictions"), ("measured", "measured")):
        if mode in (kind, "both"):
            check(
                any(len(x) for w in result for x in getattr(w, attr).values()),
                f"No {kind} rows were supplied",
            )
    return sorted(result, key=lambda w: w.name)


def read_targets(path, blocks):
    """Optional named footprint spans in the same zero-based coordinate system."""
    import csv

    lookup = {w.name: w for w in blocks}
    seen = set()
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        check(
            next(rows, None) == ["window", "label", "start", "stop"],
            "Expected window, label, start, stop (tab-separated)",
        )
        for row in rows:
            check(len(row) == 4, "Need four fields per interval")
            name, label, lo, hi = row
            check(
                name in lookup and NAME.fullmatch(label) and len(label) <= 120,
                "Invalid window or interval label",
            )
            w = lookup[name]
            key = (name, label.lower())
            check(key not in seen, "Duplicate interval")
            seen.add(key)
            lo, hi = int(lo), int(hi)
            check(w.start <= lo < hi <= w.stop, "Interval outside reported DNA")
            w.regions[label] = (lo, hi)
    check(seen, "Empty target list")
