"""Independent counts for the release. Only the Python standard library is needed."""

from collections import Counter, defaultdict
from itertools import groupby, pairwise
import csv
import gzip
import hashlib
import io
import json
from records_io import INPUT, OUTPUT, ROOT, LIBS, OBSERVED, check, load, read_csv


def combined():
    """Compute the two-enzyme table directly, without using the interval functions."""
    from records_io import restrict

    dual = load(rule="dual")
    check(restrict(dual, "gch") == load(), "Layering lost a GCH measurement")
    ids = defaultdict(set)
    facts = set()
    for w in dual:
        common = [
            i
            for i, s in enumerate(w.sites)
            if all("CG" in t or "GC" in t for t in s.triplets)
            and all(t[1] == "C" for t in s.triplets)
        ]
        for f in w.fragments:
            complete = all(c in OBSERVED for s, c in zip(w.sites, f.calls) if s.core)
            if f.lib >= 2 and not complete:
                continue
            label = "short" if f.lib >= 2 else "main"
            for i, j in pairwise(common):
                if f.calls[i] not in OBSERVED or f.calls[j] not in OBSERVED:
                    continue
                middle = f.calls[i + 1 : j].replace(".", "")
                if not middle:
                    continue
                ids[label, "exposed"].add(f.id)
                if f.calls[i] + f.calls[j] != "PP":
                    continue
                ids[label, "protected"].add(f.id)
                if "o" in middle:
                    ids[label, "lost"].add(f.id)
                    facts.add((w.k, f.id, w.sites[i].pos, w.sites[j].pos))
                elif "?" in middle:
                    ids[label, "unknown"].add(f.id)
    for label, expected in [("main", [755, 417, 29, 1]), ("short", [64, 40, 2, 1])]:
        check(
            [len(ids[label, k]) for k in ("exposed", "protected", "lost", "unknown")]
            == expected,
            "Failed dual-enzyme recount",
        )
    saved = {
        (int(r["locus"]), int(r["fragment"]), int(r["left"]), int(r["right"]))
        for r in read_csv(OUTPUT / "dual_intervals.csv")
        if r["complete"] == r["erased"] == "1"
    }
    check(facts == saved, "Dual-enzyme case keys disagree")
    return len(facts)


def long_reference():
    """Decode raw bytes independently. Run-length grouping instead of the caller or regex."""
    seqs = {r["region"]: r["context"] for r in read_csv(INPUT / "contexts.csv.gz")}
    saved = Counter()
    removed = defaultdict(set)
    for r in read_csv(OUTPUT / "ont_events.csv.gz"):
        key = r["region"], int(r["read"]), tuple(map(int, r["separator"].split("|")))
        removed[key].add(int(r["edit_position"]))
        saved[key] += 1
        check(r["joined"] == "1", "Unaccounted reclassification")
    base = ROOT.parent / "reliability" / "inputs"
    block_sizes = Counter()
    result = Counter()
    # 00 unknown, 01 accessible, 10 protected. Each byte is little endian within four positions.
    alphabet = ["".join("?oP!"[(b >> i) & 3] for i in (0, 2, 4, 6)) for b in range(256)]
    for group in ("active", "background"):
        with gzip.open(base / (group + ".bin.gz"), "rb") as f:
            while line := f.readline():
                head = json.loads(line)
                region = head["info"]["region"]
                seq = seqs.pop(region)
                p = head["p"]
                width = len(p)
                n = len(head["index"])
                marks = "".join(alphabet[v] for v in f.read((n * width + 3) // 4))
                check("!" not in marks and len(marks) >= n * width, "Malformed calls")
                for i, row in enumerate(head["index"]):
                    values = marks[i * width : (i + 1) * width]
                    blocks = []
                    a = 0
                    for symbol, vals in groupby(values):
                        b = a + sum(1 for _ in vals)
                        blocks.append((symbol, a, b))
                        a = b
                    for h in range(2, len(blocks) - 2):
                        if (
                            blocks[h][0] != "o"
                            or blocks[h - 1][0] != "P"
                            or blocks[h + 1][0] != "P"
                        ):
                            continue
                        if blocks[h - 2][0] != "o" or blocks[h + 2][0] != "o":
                            continue
                        _, a, b = blocks[h - 1]
                        _, c, d = blocks[h + 1]
                        # Compare doubled midpoint distances. The +1 in the upstream
                        # definition means the inclusive length threshold is 70.
                        if (
                            min(
                                p[b] + p[b - 1] - p[a] - p[a - 1],
                                p[d] + p[d - 1] - p[c] - p[c - 1],
                            )
                            < 138
                        ):
                            continue
                        block_sizes[c - b] += 1
                        key = (region, row, tuple(p[b:c]))
                        # A C depends on itself and on its neighboring G only if
                        # it has exactly one. For a multi-mark block take the intersection.
                        contributors = []
                        for loc in p[b:c]:
                            i0 = loc - 510
                            flanks = [
                                x for x in (loc - 1, loc + 1) if seq[x - 510] == "G"
                            ]
                            check(seq[i0] == "C" and flanks, "Unexpected target")
                            contributors.append(
                                {loc, *flanks} if len(flanks) == 1 else {loc}
                            )
                        possible = set.intersection(*contributors) & set(
                            range(512, 1536)
                        )
                        actual = removed.pop(key, set())
                        check(
                            actual == possible and saved.pop(key, 0) == len(possible),
                            "Missing or extra loss event",
                        )
                        if possible:
                            result["susceptible"] += 1
                            result["events"] += 3 * len(possible)
                        if possible and c - b > 1:
                            check(
                                c - b == 2 and p[c - 1] - p[b] == 2,
                                "Unexpected shared dependency",
                            )
                            result["double"] += 1
    check(not seqs and not saved and not removed, "Unmatched rows")
    check(
        (
            sum(block_sizes.values()),
            block_sizes[1],
            result["susceptible"],
            result["double"],
            result["events"],
        )
        == (51496, 13501, 13902, 401, 80646),
        "Break mismatch",
    )
    return block_sizes


def hybrid():
    """Check the raw P-o-P event and exact byte-for-byte reconstruction of earlier calls."""
    original = io.StringIO(newline="")
    writer = csv.writer(original, lineterminator="\n")
    writer.writerow("k lib allele length tag errors pos y core id".split())
    rows = []
    ids = defaultdict(set)
    events = []
    for w in load():
        common = [i for i, s in enumerate(w.sites) if len(set(s.triplets)) == 1]
        for f in w.fragments:
            if f.lib >= 2:
                continue
            for i in common:
                c = f.calls[i]
                s = w.sites[i]
                if c in OBSERVED:
                    rows.append(
                        (
                            w.k,
                            f.lib,
                            f.version,
                            f.length,
                            f.tag,
                            f.errors,
                            s.pos,
                            int(c == "P"),
                            int(s.core),
                            f.id,
                        )
                    )
            for i, j in pairwise(common):
                if f.calls[i] not in OBSERVED or f.calls[j] not in OBSERVED:
                    continue
                seq = {idx for idx in range(i + 1, j) if f.calls[idx] != "."}
                if not seq or any(
                    all(t in ("GCA", "GCC", "GCT") for t in s.triplets)
                    for s in w.sites[i + 1 : j]
                ):
                    continue
                ids["exposed"].add(f.id)
                if f.calls[i] + f.calls[j] != "PP":
                    continue
                ids["pp"].add(f.id)
                if any(f.calls[t] == "o" for t in seq):
                    ids["erased"].add(f.id)
                    events.append((f.id, w.sites[i].pos, w.sites[j].pos))
    writer.writerows(sorted(rows, key=lambda row: (row[-1], row[6])))
    check(
        hashlib.sha256(original.getvalue().encode()).hexdigest()
        == "403aeb05ada648bf3404237972dad8cd1fd06f2596cf7334d9b2b890cee7d1b3",
        "Original shared calls changed",
    )
    check(
        [len(ids[k]) for k in ("exposed", "pp", "erased")] == [474, 179, 14],
        "Hybrid counts",
    )
    archive = [
        (int(r["fragment"]), int(r["left"]), int(r["right"]))
        for r in read_csv(OUTPUT / "intervals.csv")
        if r["library"] in LIBS[:2] and r["primary_gap"] == r["erased"] == "1"
    ]
    check(sorted(events) == sorted(archive), "Raw interruption mismatch")
    return len(rows), len(events)


if __name__ == "__main__":
    print("Two-enzyme primary and short examples:", combined())
    print("Common calls and lost raw interruptions:", hybrid())
    sizes = long_reference()
    print(
        "Bracketed breaks by number of separating marks:", dict(sorted(sizes.items()))
    )
