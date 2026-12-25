"""Choose benchmark SNVs by coordinates, without consulting allele outcomes."""

from bisect import bisect_left, bisect_right
import argparse
import gzip
from hashlib import sha256
from itertools import chain
import json

from sources import fetch, cache_root, local_write, require

CHROM = {"chr20": 4, "chr1": 16, "chr3": 16, "chr6": 16}


def rank(chrom, x):
    return sha256(f"atlas-fiber-1|{chrom}|{x}".encode()).hexdigest()


def variants(vcf, chrom):
    for record in vcf.fetch(chrom):
        fields = record.split("\t")
        _, pos, _, ref, alt, _, flag = fields[:7]
        x = int(pos) - 1
        gt = fields[9].split(":")[0].replace("|", "/")
        require(fields[8].split(":")[0] == "GT", "Unexpected VCF format")
        ok = (
            flag == "PASS"
            and gt in {"0/1", "1/0"}
            and len(ref) == len(alt) == 1
            and ref in "ACGT"
            and alt in "ACGT"
            and alt != ref
        )
        require("<" not in alt, "Expected a small-variant VCF")
        yield x, x + len(ref), (ref, alt) if ok else None


def isolate(records, peaks, intervals):
    """Keep isolated PASS SNVs in confident sequence near an anchor.

    Use the largest end seen to date on the left and the next start
    on the right. This also rejects overlapping deletions and duplicate records.
    """
    last_end = -1
    old = None
    starts = [a for a, _ in intervals]
    require(
        all(b <= c for (a, b), (c, d) in zip(intervals, intervals[1:])),
        "BED intervals must be sorted and disjoint",
    )
    for row in chain(records, [(10**10, 10**10, None)]):
        if old is not None:
            x, end, change = old
            require(x <= row[0], "Unsorted VCF")
            if change and last_end <= x - 1024 and row[0] >= x + 1024:
                j = bisect_left(peaks, x - 35)
                k = bisect_right(starts, x - 1024) - 1
                if (
                    j < len(peaks)
                    and peaks[j] <= x + 35
                    and k >= 0
                    and x + 1024 <= intervals[k][1]
                ):
                    yield x, *change
            last_end = max(last_end, end)
        old = row


def choose(eligible, chrom, limit):
    chosen = []
    for x, ref, alt in sorted(eligible, key=lambda v: rank(chrom, v[0])):
        if all(abs(x - y[0]) >= 50000 for y in chosen):
            chosen.append((x, ref, alt))
            if len(chosen) == limit:
                break
    return chosen


def select_candidates(d, limits, extend=False):
    """Partition a coordinate-only selection. None means no limit on that chromosome."""
    import pysam

    fetch(d, ["peaks.bed.gz", "hg001.bed", "hg001.vcf.gz", "hg001.vcf.gz.tbi"])
    peaks = {c: [] for c in limits}
    with gzip.open(d / "peaks.bed.gz", "rt") as f:
        for row in f:
            c, a, b, *_ = row.split("\t", 3)
            if c in limits:
                peaks[c].append((int(a) + int(b)) // 2)
    beds = {c: [] for c in limits}
    with (d / "hg001.bed").open() as f:
        for row in f:
            c, a, b = row.split()[:3]
            if c in limits:
                beds[c].append((int(a), int(b)))
    cohort, remaining = [], []
    with pysam.TabixFile(str(d / "hg001.vcf.gz")) as vcf:
        for c, n in limits.items():
            options = list(isolate(variants(vcf, c), sorted(peaks[c]), beds[c]))
            keep = choose(
                options,
                c,
                len(options) if n is None or (extend and c != "chr20") else n,
            )
            print(
                c,
                len(peaks[c]),
                "pooled peaks,",
                len(options),
                "eligible,",
                len(keep),
                "selected",
                flush=True,
            )
            for i, (x, ref, alt) in enumerate(keep, 1):
                output = cohort if n is None or i <= n else remaining
                output.append([f"{c[3:]}-{i:02d}", c, x, ref, alt])
    return cohort, remaining


def prepare(d, extend=False):
    cohort, remaining = select_candidates(d, CHROM, extend)
    if extend:
        require(
            cohort == json.loads((d / "cohort.json").read_text()),
            "Original selection changed",
        )
        local_write(d / "holdout.json", json.dumps(remaining).encode())
        return remaining
    local_write(d / "cohort.json", json.dumps(cohort).encode())
    return cohort


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    prepare(cache_root(ap.parse_args().directory))
