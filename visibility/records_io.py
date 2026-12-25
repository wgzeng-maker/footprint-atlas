"""Portable, deterministic measurement grids. Coordinates increase along the sequenced strand."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
from dataclasses import dataclass, replace
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "inputs"
OUTPUT = ROOT / "results"
LIBS = ("CII", "CI", "CIII", "CIV")
VERSIONS = ("B6", "CAST")
OBSERVED = "oP"  # accessible, protected


def check(condition, why):
    if not condition:
        raise ValueError(why)


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_csv(path):
    path = Path(path)
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def write_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = io.StringIO(newline="")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(fields.split())
    writer.writerows(rows)
    data = text.getvalue().encode("utf-8")
    if path.name.endswith(".gz"):
        # Fixed header including OS identifier, so replays are stable on other platforms.
        out = io.BytesIO()
        with gzip.GzipFile(fileobj=out, mode="wb", filename="", mtime=0) as f:
            f.write(data)
        data = out.getvalue()
    path.write_bytes(data)


def gch(trimer):
    return len(trimer) == 3 and trimer[:2] == "GC" and trimer[2] in "ACT"


def dual(trimer):
    return len(trimer) == 3 and trimer[1] == "C" and "G" in (trimer[0], trimer[2])


def single_context(trimer):
    return dual(trimer) and trimer != "GCG"


RULES = {"gch": gch, "dual": dual, "no_gcg": single_context}


@dataclass(frozen=True)
class Site:
    pos: int
    triplets: tuple[str, str]
    core: bool
    rule: str = "gch"

    def available(self, version):
        return RULES[self.rule](self.triplets[version])

    @property
    def shared(self):
        return self.triplets[0] == self.triplets[1] and self.available(0)

    @property
    def both(self):
        return self.available(0) and self.available(1)

    @property
    def category(self):
        if self.shared:
            return "same"
        if self.both:
            return "changed_H" if self.rule == "gch" else "changed_context"
        return "B6_only" if self.available(0) else "CAST_only"


@dataclass(frozen=True)
class Fragment:
    id: int
    lib: int
    version: int
    length: int
    tag: int
    errors: int
    tight: bool
    calls: str


@dataclass(frozen=True)
class Locus:
    k: int
    chrom: int
    tag0: int
    sites: tuple[Site, ...]
    fragments: tuple[Fragment, ...]

    def validate(self):
        pos = [s.pos for s in self.sites]
        check(
            sorted(set(pos)) == pos and pos and pos[0] >= -512 and pos[-1] < 512,
            "Bad site coordinates",
        )
        check(
            sum(s.core for s in self.sites) == 4, "Expected four original control sites"
        )
        for s in self.sites:
            check(
                all(len(t) == 3 and set(t) <= set("ACGT") for t in s.triplets),
                "Bad triplet",
            )
            check(
                any(map(RULES[s.rule], s.triplets)) and (not s.core or s.shared),
                "Bad target",
            )
        check(
            all(
                sum(f.lib == lib and f.version == v for f in self.fragments) >= 3
                for lib in range(2)
                for v in range(2)
            ),
            "Missing group",
        )
        for f in self.fragments:
            check(
                (155 <= f.length <= 400 if f.lib < 2 else 105 <= f.length <= 300)
                and 8 <= f.tag < f.length - 8,
                "Invalid alignment",
            )
            check(
                0 <= f.errors <= 4 and (not f.tight or f.errors <= 1), "Mismatch filter"
            )
            for s, c in zip(self.sites, f.calls, strict=True):
                in_span = 5 <= f.tag + s.pos < f.length - 5
                allowed = "oP?" if s.available(f.version) else "."
                check(
                    c in (allowed if in_span else "~"),
                    "Call incompatible with sequence or span",
                )
                check(f.lib >= 2 or not s.core or c in OBSERVED, "Missing control call")


def restrict(loci, rule):
    """Apply an eligibility rule to the two-enzyme data without changing membership."""
    result = []
    for w in loci:
        check(
            all(s.rule == "dual" for s in w.sites),
            "Restriction requires the complete target list",
        )
        ix = [i for i, s in enumerate(w.sites) if any(map(RULES[rule], s.triplets))]
        grid = tuple(replace(w.sites[i], rule=rule) for i in ix)
        reads = []
        for f in w.fragments:
            calls = "".join(
                f.calls[i] if f.calls[i] == "~" or site.available(f.version) else "."
                for i, site in zip(ix, grid, strict=True)
            )
            reads.append(replace(f, calls=calls))
        restricted = replace(w, sites=grid, fragments=tuple(reads))
        restricted.validate()
        result.append(restricted)
    return result


def load(path=INPUT, rule="gch"):
    if rule == "no_gcg":
        return restrict(load(path, "dual"), "no_gcg")
    check(rule in ("gch", "dual"), "Unknown rule")
    prefix = "dual_" if rule == "dual" else ""
    grids, reads = {}, {}
    ids, geometry = set(), set()
    for row in read_csv(path / (prefix + "sites.csv.gz")):
        k = int(row["locus"])
        key = (k, int(row["chr"]), int(row["tag0"]))
        grids.setdefault(key, []).append(
            Site(
                int(row["offset"]),
                (row["B6"], row["CAST"]),
                bool(int(row["core"])),
                rule,
            )
        )
    check(len({key[0] for key in grids}) == len(grids), "Duplicated locus label")
    for r in read_csv(path / (prefix + "fragments.csv.gz")):
        k = int(r["locus"])
        f = Fragment(
            int(r["fragment"]),
            LIBS.index(r["library"]),
            VERSIONS.index(r["version"]),
            int(r["length"]),
            int(r["tag"]),
            int(r["errors"]),
            bool(int(r["tight"])),
            r["calls"],
        )
        signature = (k, f.lib, f.length, f.tag)
        check(f.id not in ids and signature not in geometry, "Duplicate fragment")
        ids.add(f.id)
        geometry.add(signature)
        reads.setdefault(k, []).append(f)
    check(set(reads) == {key[0] for key in grids} and grids, "Missing grid or fragment")
    result = []
    for (k, chrom, tag), grid in sorted(grids.items()):
        locus = Locus(k, chrom, tag, tuple(grid), tuple(reads[k]))
        locus.validate()
        result.append(locus)
    return result
