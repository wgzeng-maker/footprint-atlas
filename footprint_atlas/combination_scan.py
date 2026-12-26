"""Compare single changes at different bases, with a common grid per window."""

from itertools import combinations
import csv
from pathlib import Path

import numpy as np

from . import data, shapes, triple_scan
from .core import check
from .combination_search import Space, FAMILIES, segments, BATCH
from .combination_evidence import case
from .patch_search import SPANS
from . import __version__
from . import store

FORMAT = "footprint-atlas/combinations/1"


def ctcf():
    """Existing CTCF annotations. Never used for pilot selection."""
    here = Path(__file__).parent
    root = here / "_engine" if (here / "_engine").is_dir() else here.parent
    path = root / "hidden/results/primary.csv"
    check(
        store.digest(path)
        == "98f863b25177dc22e32141e4259e189e806fac453746ddf523978664678fcbd0",
        "Changed CTCF annotation table",
    )
    out = {}
    with path.open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["changes"] != "1":
                continue
            record = None
            if row["motif_status"] == "scored":
                record = dict(
                    start=int(row["motif_start"]),
                    strand=row["strand"],
                    bits=float(row["wt_bits"]),
                    after=float(row["edit_bits"]),
                    strong=row["prior"] == "1",
                )
            out[row["edit"]] = record
    return out


def annotate(doc):
    if doc["source"] == "archive":
        index = ctcf()
        for w in doc["windows"]:
            scores = {s: index[w["window"] + "-" + s] for s in w["singles"]}
            w["motifs"] = scores
            for c in w["combinations"]:
                a, b = scores[c["first"]], scores[c["second"]]
                c["motif"] = (
                    None
                    if not a or not b
                    else bool(
                        a["strong"]
                        and b["strong"]
                        and a["start"] == b["start"]
                        and a["strand"] == b["strand"]
                    )
                )
    return doc


def demo():
    """Every two positions predicted to disagree. No triple has this property."""
    pos = np.asarray([12, 16, 20])
    x = {
        "WT": np.repeat([0, 7], 32),
        "A45T": np.tile(range(8), 8),
        "C55A": np.tile([1, 2, 3, 0, 6, 7, 4, 5], 8),
        "A45T+C55A": np.tile([1, 6, 3, 4], 16),
    }
    values = {
        t: np.tile(((v[:, None] >> [2, 1, 0]) & 1).astype(np.int8), (3, 1))
        for t, v in x.items()
    }
    wt = values["WT"][:64].copy()
    wt[7::8, :] = -1
    wt[6::8, 1] = -1
    return data.Block(
        "demo",
        0,
        80,
        {t: pos for t in x},
        values,
        {"WT": wt},
        {"A45T": (45,), "C55A": (55,), "A45T+C55A": (45, 55)},
        "Constructed example with repeated rows",
        "synthetic",
        alleles={
            "A45T": ((45, "T"),),
            "C55A": ((55, "A"),),
            "A45T+C55A": ((45, "T"), (55, "A")),
        },
    )


def opportunities(w):
    tags = ("WT", *sorted(t for t, c in w.edits.items() if len(c) == 1))
    for i, j in combinations(range(1, len(tags)), 2):
        a, b = tags[i], tags[j]
        p, q = int(w.edits[a][0]), int(w.edits[b][0])
        if p == q:
            continue
        key = w.key(a + "+" + b if p < q else b + "+" + a)
        yield i, j, dict(key=key, first=a, second=b, changes=[p, q])


def definition(span):
    return dict(width=span.width, minimum=span.minimum, fraction=list(span.fraction))


def screen(
    blocks,
    source,
    *,
    guard=5,
    shared=False,
    window=None,
    combo=None,
    short=SPANS["short"],
    long=SPANS["long"],
    progress=None,
):
    check(type(guard) is int and guard >= 0, "Guard must be nonnegative")
    check(not window or not combo, "Select a window or one combination")
    total = 0
    identifiers = set()
    groups = []
    for w in blocks:
        group = []
        for i, j, meta in opportunities(w):
            key = meta["key"].lower()
            check(
                key not in identifiers,
                "Ambiguous combination ID. Use distinct window and version names",
            )
            identifiers.add(key)
            total += len(FAMILIES)
            if window and w.name != window:
                continue
            if combo and meta["key"] != combo:
                # Older W doubles sometimes list substitutions in reverse
                # coordinate order. Only the verified archive has this alias.
                if not w.archive_original:
                    continue
                swap = "+".join(reversed(meta["key"][len(w.name) + 1 :].split("+")))
                if swap not in w.edits or w.key(swap) != combo:
                    continue
            group.append((i, j, meta))
        if group:
            groups.append((w, group))
    check(
        groups,
        "Need two matching single substitutions at different positions in a window",
    )
    windows = []
    for w, group in groups:
        g = shapes.prepare(w, guard, shared, keep_sparse=True)
        changes = [int(w.edits[t][0]) for t in g.tags[1:]]
        parts = segments(w.start, w.stop, changes, guard)
        space = Space(g.versions[:, :BATCH], g.sites, parts, short, long)
        cases = []
        for i, j, meta in group:
            rows = case(space, g, i, j, total)
            cases.append(dict(**meta, rules=rows))
        windows.append(
            dict(
                **triple_scan.region(w, g),
                singles=dict(zip(g.tags[1:], changes, strict=True)),
                combinations=cases,
            )
        )
        if progress:
            progress(w.name, len(cases))
    return dict(
        format=FORMAT,
        version=__version__,
        source=source,
        tests=total,
        guard=guard,
        shared=shared,
        short=definition(short),
        long=definition(long),
        windows=windows,
    )
