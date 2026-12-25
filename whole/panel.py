"""Panel adapters. A column means one assay cytosine at a fixed, zero-based DNA coordinate."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import re
import sys
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
WIDTHS = (15, 30, 50, 147)
NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.+-]*")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def pack(row):
    return "|".join(map(str, row))


def unpack(s):
    return list(map(int, s.split("|"))) if s else []


def number(x):
    if isinstance(x, (bool, np.bool_)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        check(np.isfinite(x), "Nonfinite output")
        return f"{x:.12g}"
    if isinstance(x, (int, np.integer)):
        return int(x)
    return x


@contextmanager
def writing(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with (
            path.open("wb") as stream,
            gzip.GzipFile(fileobj=stream, mode="wb", mtime=0, filename="", compresslevel=5) as gz,
            io.TextIOWrapper(gz, encoding="utf-8", newline="") as f,
        ):
            yield f
    else:
        with path.open("w", encoding="utf-8", newline="") as f:
            yield f


def save(path, rows, columns=None):
    with writing(path) as f:
        out = csv.writer(f, lineterminator="\n")
        if columns is not None:
            out.writerow(columns)
        for r in rows:
            if columns is None:
                columns = tuple(r)
                out.writerow(columns)
            check(r.keys() == set(columns), "Unexpected columns in " + str(path))
            out.writerow([number(r[k]) for k in columns])


def read(path):
    path = Path(path)
    with (
        gzip.open(path, "rt", encoding="utf-8", newline="")
        if path.suffix == ".gz"
        else path.open(encoding="utf-8", newline="")
    ) as f:
        return list(csv.DictReader(f))


def dump(path, data):
    with writing(path) as f:
        json.dump(
            data, f, default=number, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2
        )
        f.write("\n")


def assay(seq, lo, hi, mode="all"):
    check(mode in ("all", "gch"), "Unknown assay filter")

    def ok(i):
        before = i > 0 and seq[i - 1] == "G"
        after = i + 1 < len(seq) and seq[i + 1] == "G"
        if mode == "all":
            return before or after
        return before and i + 1 < len(seq) and seq[i + 1] in "ACT"

    return np.array([i for i in range(lo, hi) if seq[i] == "C" and ok(i)], int)


def context(seq, i):
    trip = ("-" + seq + "-")[i : i + 3]
    return ("G" if trip[0] == "G" else "H") + "C" + ("G" if trip[-1] == "G" else "H")


def binary(rows, n, kind):
    check(
        isinstance(rows, list) and all(isinstance(s, str) and len(s) == n for s in rows),
        f"{kind} rows must use one character per supplied coordinate",
    )
    check(all(set(s) <= {"0", "1", "?"} for s in rows), f"{kind} calls must be 0, 1 or ?")
    raw = np.frombuffer("".join(rows).encode("ascii"), np.uint8).astype(np.int8) - 48
    raw[raw == 15] = -1
    return raw.reshape(len(rows), n)


@dataclass
class Sample:
    name: str
    dna: str
    sites: np.ndarray
    observed: np.ndarray
    model: np.ndarray

    def validate(self, lo, hi):
        check(NAME.fullmatch(self.name) is not None, "Invalid sequence name " + self.name)
        check(
            0 <= lo < hi <= len(self.dna) and set(self.dna) <= set("ACGT"),
            "Require A/C/G/T and a valid output interval",
        )
        check(
            np.array_equal(self.sites, assay(self.dna, lo, hi)),
            "Assay mask inconsistent with DNA at " + self.name,
        )
        for a in (self.observed, self.model):
            check(
                a.ndim == 2 and a.shape[1] == len(self.sites) and np.isin(a, [-1, 0, 1]).all(),
                "Unexpected call matrix " + self.name,
            )

    def pick(self, where, kind="observed"):
        idx = np.searchsorted(self.sites, where)
        check(
            (idx < len(self.sites)).all() and np.array_equal(self.sites[idx], where),
            "Unassayable positions requested",
        )
        return getattr(self, kind)[:, idx]


@dataclass
class Region:
    name: str
    label: str
    lo: int
    hi: int
    samples: dict[str, Sample]
    seed: int | None = None
    first: int | None = None
    chrom: str | None = None

    @property
    def ref(self):
        return self.samples["WT"]

    def validate(self):
        check(isinstance(self.name, str) and NAME.fullmatch(self.name), "Invalid window label")
        check("WT" in self.samples, "Need one WT in " + self.name)
        for k, s in self.samples.items():
            correct = s.name == k and len(s.dna) == len(self.ref.dna)
            check(correct, "Only equal-length, aligned sequences can be compared")
            s.validate(self.lo, self.hi)

    def edits(self, name):
        return np.array(
            [
                i
                for i, (a, b) in enumerate(zip(self.ref.dna, self.samples[name].dna, strict=True))
                if a != b
            ],
            int,
        )


def replace(ref, label):
    seq = list(ref)
    seen = set()
    for part in label.split("+"):
        m = re.fullmatch(r"([ACGT])(\d+)([ACGT])", part)
        check(m is not None, "Bad edit " + part)
        old, i, new = m.groups()
        i = int(i)
        check(i not in seen and i < len(seq) and old != new and seq[i] == old, "Bad allele " + part)
        seq[i] = new
        seen.add(i)
    return "".join(seq)


def load_panel():
    """Checksum-pinned original panel. Check every base and map, including doubles."""
    sys.path.insert(0, str(ROOT / "coupling"))
    import study

    check(Path(study.__file__).resolve() == ROOT / "coupling/study.py", "Wrong panel loader")
    truth = {r["window"]: r for r in read(ROOT / "coupling/inputs/recount.csv")}
    out = []
    for k, w in sorted(study.load().items()):
        audit = truth[k]
        check(
            audit["exact"] == "1" and audit["region"] == w.region and audit["dna"] == "1",
            k + " coordinate audit",
        )
        samples = {}
        for label, model in sorted(w.arrays.items()):
            dna = w.dna if label == "WT" else replace(w.dna, label)
            measured = w.observed if label == "WT" else np.empty((0, len(w.calls)), np.int8)
            samples[label] = Sample(label, dna, w.calls, measured, model)
        r = Region(
            k,
            w.region,
            512,
            1536,
            samples,
            w.seed,
            int(audit["first_base"]),
            w.region.split(":")[0],
        )
        r.validate()
        out.append(r)
    check(sum(len(r.samples) - 1 for r in out) == 790, "Wrong number of comparisons")
    return out


def from_json(doc):
    """Input for new sequences, sparse experimental rows and/or existing predictions."""
    check(
        isinstance(doc, dict)
        and set(doc) == {"windows"}
        and isinstance(doc["windows"], list)
        and doc["windows"],
        "Expected a nonempty windows list",
    )
    output = {}
    for w in doc["windows"]:
        check(
            isinstance(w, dict)
            and {"name", "samples"} <= set(w) <= {"name", "samples", "interval"},
            "Expected window name, samples and optional interval",
        )
        key = w["name"]
        check(isinstance(key, str) and key not in output, "Duplicate or missing window identifier")
        check(isinstance(w["samples"], dict) and "WT" in w["samples"], "Need WT sample")
        ss = {}
        for label, v in w["samples"].items():
            check(
                isinstance(v, dict)
                and "dna" in v
                and set(v) <= {"dna", "positions", "observed", "model"}
                and isinstance(v["dna"], str),
                "Bad sample record " + label,
            )
            dna = v["dna"].upper()
            interval = w.get("interval", [0, len(dna)])
            check(
                isinstance(interval, list)
                and len(interval) == 2
                and all(type(i) is int for i in interval),
                "Interval must be [start, end)",
            )
            lo, hi = interval
            check(0 <= lo < hi <= len(dna), "Interval out of range")
            sites = assay(dna, lo, hi)
            given = v.get("positions", sites.tolist())
            check(
                isinstance(given, list)
                and all(type(p) is int for p in given)
                and given == sorted(set(given))
                and set(given) <= set(sites),
                "Positions must be distinct ordered eligible cytosines",
            )

            def matrix(t):
                a = binary(v.get(t, []), len(given), t)
                result = np.full((len(a), len(sites)), -1, np.int8)
                result[:, np.searchsorted(sites, np.asarray(given, int))] = a
                return result

            ss[label] = Sample(label, dna, sites, matrix("observed"), matrix("model"))
        r = Region(key, key, lo, hi, ss)
        r.validate()
        output[key] = r
    return list(output.values())


def from_fasta(path):
    seqs = defaultdict(list)
    key = None
    for s in path.read_text().splitlines():
        if not s.strip():
            continue
        if s.startswith(">"):
            token = s[1:].split()
            check(token and token[0] not in seqs, "FASTA needs distinct names")
            key = token[0]
            seqs[key] = []
        else:
            check(key is not None, "Expected a FASTA header")
            seqs[key].append(s.strip())
    return from_json(
        dict(windows=[dict(name=k, samples={"WT": dict(dna="".join(v))}) for k, v in seqs.items()])
    )


def load(path=None):
    if not path:
        return load_panel()
    p = Path(path)
    if p.suffix.lower() in (".fa", ".fna", ".fasta"):
        return from_fasta(p)
    if p.is_dir():
        # The full-window Footprint Atlas working format.
        desc = p / "regions.json" if (p / "regions.json").exists() else p / "network.json"
        data = json.loads(desc.read_text())
        reads = json.loads((p / "reads.json").read_text())
        info = {w["id"]: w for w in (data if isinstance(data, list) else data["regions"])}
        orig = (
            json.loads((p / "originals.json").read_text())
            if (p / "originals.json").exists()
            else {}
        )
        items = []
        for key, v in reads.items():
            seq = info[key]["dna"]
            check(len(seq) == 2048 and "WT" in v["variants"], "Expected Atlas full-window data")
            obs = v.get("measured", orig.get(key, {}).get("measured", []))
            if key in orig:
                check(orig[key]["positions"] == v["positions"], "Observed positions mismatch")
            ss = {}
            for lab, draws in v["variants"].items():
                dna = seq if lab == "WT" else replace(seq, lab)
                ss[lab] = dict(
                    dna=dna,
                    positions=v["positions"],
                    model=draws,
                    observed=obs if lab == "WT" else [],
                )
            items.append(dict(name=key, interval=[512, 1536], samples=ss))
        return from_json(dict(windows=items))
    return from_json(json.loads(p.read_text()))


def extract(regions, key):
    found = [w for w in regions if w.name == key]
    check(len(found) == 1, "Unknown region " + key)
    return found[0]


def sites_for(w, s, mode):
    return s.sites if mode == "all" else assay(s.dna, w.lo, w.hi, mode)


def common(w, s, mode="all", guard=5):
    """Exact overlap, including every unaffected position. Never shift a readout."""
    c = np.intersect1d(sites_for(w, w.ref, mode), sites_for(w, s, mode))
    if guard < 0:
        return c
    return c[
        np.array(
            [
                s.dna[max(i - guard, 0) : i + guard + 1]
                == w.ref.dna[max(i - guard, 0) : i + guard + 1]
                for i in c
            ],
            bool,
        )
    ]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
