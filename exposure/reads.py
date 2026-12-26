"""Strict, reporter-specific audit of paired amplicons with known endpoints.

The input nucleotide strings are discarded after projection. The analysis
returns grouped counts and quality controls, never individual identifiers.
"""

from dataclasses import dataclass
import gzip
import hashlib
import io
import re

import numpy as np
from activation.extract import require
from expression.location import UPSTREAM_SHA, OFFSET
from expression.source import REGIONS

BP = 630
SHORT = 235
LONG = 374
C, T = ord("C"), ord("T")
COMP = bytes.maketrans(b"ATGC", b"TACG")
COLLAPSE = bytes.maketrans(b"C", b"T")
PROBES = np.array(
    [
        32,
        41,
        50,
        82,
        85,
        97,
        123,
        159,
        164,
        190,
        198,
        214,
        223,
        230,
        257,
        268,
        277,
        281,
        302,
        307,
        313,
        321,
        342,
        345,
        352,
        361,
        382,
        391,
        397,
        401,
        422,
        425,
        432,
        441,
        462,
        472,
        478,
        481,
        502,
        507,
        512,
        516,
        521,
        542,
        545,
        549,
        555,
        561,
        570,
        579,
        582,
        588,
        601,
    ]
)
EDGES = [k + i for k in range(281, 522, 40) for i in (0, 21)]
D = PROBES < 136
P = (PROBES >= 136) & (PROBES <= 195)
E = np.isin(PROBES, EDGES)
G = (PROBES >= 281) & (PROBES <= 542) & ~E
F = PROBES > 542
OUT = ~(G | E)
GROUPS = {
    "down": D,
    "gap": G,
    "core": P,
    "edge": E,
    "far": F,
    "outer": OUT,
    "total": PROBES >= 0,
}
METHODS = ("gapped", "fixed", "tight", "relaxed")
QC = (
    "assigned",
    "converted",
    "complete",
    "called_down",
    "called_gap",
    "dist_short",
    "dist_long",
    "unexpected_short",
    "control_short",
    "unexpected_long",
    "control_long",
)


def as_array(seq):
    return np.frombuffer(seq, dtype=np.uint8)


def rc(seq):
    return seq.translate(COMP)[::-1]


@dataclass
class Frame:
    start: int
    stop: int
    short: bytes
    long: bytes
    others: list
    neutral: np.ndarray


def templates(raw):
    """The 29 reporter sequences in the verified reference, in read orientation."""
    require(hashlib.sha256(raw).hexdigest() == UPSTREAM_SHA, "opJS45 checksum")
    refs = {}
    for r in raw.split(b">")[1:]:
        name, *lines = r.splitlines()
        seq = rc(b"".join(lines).upper())
        if name.startswith((b"opJS4_", b"opJS5_")):
            require(len(seq) == BP, "Reference length")
            refs[name.split()[0].decode("ascii")] = seq
    target = refs[REGIONS["reporter"]]
    require(
        len(refs) == 29
        and all(x[: SHORT + OFFSET] == target[: SHORT + OFFSET] for x in refs.values()),
        "Panel",
    )
    return refs


def non_targets(target):
    """Omit GpC, CpG, primer ends and the central gap in both studies."""
    return np.array(
        [
            j
            for j in range(32, 602)
            if (j < SHORT or j >= BP - LONG)
            and target[j] == C
            and target[j - 1] != 71
            and target[j + 1] != 71
        ]
    )


def reference(raw, study):
    require(study in ("costa", "doughty"), "Unknown study")
    refs = templates(raw)
    target = refs.pop(REGIONS["reporter"])
    start, stop = (OFFSET, OFFSET + 600) if study == "costa" else (0, BP)
    grid = [
        m.start() + 1 + OFFSET
        for m in re.finditer(b"GC(?!G)", target[OFFSET : OFFSET + 600])
    ]
    require(grid == PROBES.tolist(), "Unexpected GpC positions")
    require(
        all((start <= p < start + SHORT) ^ (stop - LONG <= p < stop) for p in PROBES),
        "Ambiguous coverage",
    )
    neutral = non_targets(target)
    require(len(neutral) == 86, "Unexpected control positions")

    def long_end(s):
        return s[stop - LONG : stop].translate(COLLAPSE)

    return Frame(
        start,
        stop,
        target[start : start + SHORT].translate(COLLAPSE),
        long_end(target),
        [long_end(s) for s in refs.values()],
        neutral,
    )


def fastq(stream):
    with gzip.GzipFile(fileobj=stream) as f:
        for line in f:
            seq = f.readline().rstrip()
            plus = f.readline()
            quality = f.readline().rstrip()
            require(
                line.startswith(b"@")
                and plus.startswith(b"+")
                and len(seq) == len(quality),
                "Invalid FASTQ",
            )
            key = line.split(None, 1)[0].removesuffix(b"/1").removesuffix(b"/2")
            yield key, seq


def batches(first, second, batch=4096):
    """Return both mates in cytosine orientation, shorter end first."""
    lo, hi = [], []
    for (k, x), (j, y) in zip(fastq(first), fastq(second), strict=True):
        require(k == j, "Mate IDs differ")
        if len(x) == LONG:
            x, y = y, x
        require(len(x) == SHORT and len(y) == LONG, "Unexpected read lengths")
        lo.append(x)
        hi.append(rc(y))
        if len(lo) == batch:
            yield lo, hi
            lo, hi = [], []
    if lo:
        yield lo, hi


def mismatch(seq, ref):
    return np.count_nonzero(seq != as_array(ref), axis=1)


def fixed(frame, lo, hi):
    """Require a unique, ungapped alignment after collapsing both C and T."""
    low = as_array(b"".join(lo).translate(COLLAPSE)).reshape(len(lo), -1)
    high = as_array(b"".join(hi).translate(COLLAPSE)).reshape(len(hi), -1)
    d1 = mismatch(low, frame.short)
    d2 = mismatch(high, frame.long)
    candidate = np.flatnonzero((d1 <= 9) & (d2 <= 15))
    if len(candidate):
        sub = high[candidate]
        margin = (
            np.minimum.reduce([mismatch(sub, x) for x in frame.others]) - d2[candidate]
        )
        candidate = candidate[margin >= 4]
    return candidate, d1[candidate], d2[candidate]


def project(frame, lo, hi, idx):
    # The nine overlapping bases in the Costa mates contain no eligible
    # sites. The coverage check in reference() is mandatory.
    a = np.zeros((len(idx), BP), dtype=np.uint8)
    a[:, frame.start : frame.start + SHORT] = as_array(b"".join(lo)).reshape(-1, SHORT)[
        idx
    ]
    a[:, frame.stop - LONG : frame.stop] = as_array(b"".join(hi)).reshape(-1, LONG)[idx]
    return a


def restore(query, cigar, n):
    """Put the original bases on the reference. A deleted base is unknown."""
    if "I" not in cigar and "D" not in cigar:
        require(len(query) == n, "Bad ungapped projection")
        return query
    pos = 0
    out = bytearray()
    for length, op in re.findall(r"(\d+)([=XID])", cigar):
        length = int(length)
        if op == "D":
            out.extend(b"N" * length)
        else:
            if op != "I":
                out.extend(query[pos : pos + length])
            pos += length
    require(pos == len(query) and len(out) == n, "Bad gapped projection")
    return out


def competitors(frame):
    from edlib import align

    return sorted((align(frame.long, t)["editDistance"], t) for t in frame.others)


def gapped(frame, other, lo, hi):
    """Global edit distance. All other references share the short mate."""
    from edlib import align

    out = np.zeros((len(lo), BP), dtype=np.uint8)
    d1 = np.empty(len(lo), dtype=int)
    d2 = np.empty(len(lo), dtype=int)
    count = 0
    for x, y in zip(lo, hi, strict=True):
        high = y.translate(COLLAPSE)
        h = align(high, frame.long, k=19, task="path")
        d = h["editDistance"]
        if d < 0:
            continue
        # By the triangle inequality a competitor at distance > 2d+3
        # from the target cannot come within three edits of our score.
        if any(
            align(high, ref, k=d + 3)["editDistance"] >= 0
            for dist, ref in other
            if dist <= 2 * d + 3
        ):
            continue
        short_match = align(x.translate(COLLAPSE), frame.short, k=12, task="path")
        if short_match["editDistance"] < 0:
            continue
        out[count, frame.start : frame.start + SHORT] = as_array(
            restore(x, short_match["cigar"], SHORT)
        )
        out[count, frame.stop - LONG : frame.stop] = as_array(
            restore(y, h["cigar"], LONG)
        )
        d1[count] = short_match["editDistance"]
        d2[count] = d
        count += 1
    return out[:count], d1[:count], d2[:count]


def conversion(neutral):
    ok = (neutral == C) | (neutral == T)
    n = ok.sum(axis=1)
    converted = (n * 10 >= 9 * neutral.shape[1]) & (
        20 * (neutral == C).sum(axis=1) <= n
    )
    return ok, converted


def clean(frame, a, d1, d2):
    neutral = a[:, frame.neutral]
    ok, converted = conversion(neutral)
    targets = a[:, PROBES]
    called = (targets == C) | (targets == T)
    complete = called.all(axis=1)
    keep = converted & complete

    def count(mask):
        return int(mask.sum())

    qc = np.array(
        [
            len(a),
            count(converted),
            count(keep),
            count(called[converted][:, D]),
            count(called[converted][:, G]),
            d1[keep].sum(),
            d2[keep].sum(),
            *[
                v
                for h in (frame.neutral < SHORT, frame.neutral >= SHORT)
                for v in (count((neutral[keep][:, h] == C)), count(ok[keep][:, h]))
            ],
        ],
        dtype=np.int64,
    )
    calls = np.where(called[converted], targets[converted] == C, -1).astype(np.int8)
    return qc, calls


def data(first, second, ref, study, methods=METHODS):
    frame = reference(ref, study)
    other = competitors(frame) if set(methods) & {"gapped", "relaxed"} else None
    owned = {k: [] for k in methods}
    qc = {k: np.zeros(len(QC), dtype=np.int64) for k in methods}
    n = 0
    for lo, hi in batches(io.BytesIO(first), io.BytesIO(second)):
        n += len(lo)
        if "fixed" in methods or "tight" in methods:
            idx, d1, d2 = fixed(frame, lo, hi)
            a = project(frame, lo, hi, idx)
        if other is not None:
            b, e1, e2 = gapped(frame, other, lo, hi)
        for k in methods:
            if k == "fixed":
                tup = a, d1, d2
            elif k == "tight":
                sel = (d1 <= 5) & (d2 <= 9)
                tup = a[sel], d1[sel], d2[sel]
            elif k == "relaxed":
                tup = b, e1, e2
            elif k == "gapped":
                sel = (e1 <= 9) & (e2 <= 15)
                tup = b[sel], e1[sel], e2[sel]
            else:
                raise ValueError("Unknown mapping rule")
            stat, marks = clean(frame, *tup)
            qc[k] += stat
            owned[k].append(marks)
    return n, {k: (qc[k], np.vstack(owned[k])) for k in methods}
