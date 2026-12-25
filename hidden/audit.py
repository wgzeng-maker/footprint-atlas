"""Independent integer recount of every primary site and pair. Standard library only."""

from collections import Counter
import csv
import gzip
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
LOW = (1 << 64) - 1


def ensure(test, what):
    if not test:
        raise ValueError("Recount mismatch at " + what)


def rows(filename, folder=RESULTS):
    path = folder / filename
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        yield from csv.DictReader(f)


def columns(r):
    """Read column bits of a little-endian row-major matrix into Python integers."""
    p = list(map(int, r["positions"].split("|")))
    raw = int.from_bytes(bytes.fromhex(r["calls"]), "little")
    bits = f"{raw:0{192 * len(p)}b}"[::-1]
    ensure(len(bits) == len(p) * 192, r["window"])
    return {j: int(bits[a :: len(p)][::-1], 2) for a, j in enumerate(p)}


def unpack():
    z = {}
    for r in rows("draws.csv.gz", HERE.parent / "variants"):
        z.setdefault(r["window"], {})[r["version"]] = columns(r)
    return z


def different(wt, edited):
    return (edited & LOW).bit_count() - (wt & LOW).bit_count(), (
        edited >> 64
    ).bit_count() - (wt >> 64).bit_count()


def recount(x, y, tag, start):
    edits = [int(change[1:-1]) for change in tag.split("+")]
    pos = [j for j in x if all(abs(j - e) >= 6 for e in edits)]
    ensure(list(x) == list(y) and len(pos) >= 2, tag)
    m = {j: different(x[j], y[j]) for j in pos}
    early = max(abs(u) for u, v in m.values())
    late = max(abs(v) for u, v in m.values())
    early_peak = 0
    two = whole = any_check = halves = 0
    win = None
    high = 0
    switches = 0
    for j in pos:
        switches |= x[j] ^ y[j]
    for i, j in combinations(pos, 2):
        old = x[i] ^ x[j]
        new = y[i] ^ y[j]
        flip = old ^ new
        high = max(
            high,
            ((old & flip) >> start).bit_count(),
            ((new & flip) >> start).bit_count(),
        )
        # A mismatch in the old version and a match in the new one is a gain.
        f = (old & LOW).bit_count() - (new & LOW).bit_count()
        a = ((old >> 64) & LOW).bit_count() - ((new >> 64) & LOW).bit_count()
        b = (old >> 128).bit_count() - (new >> 128).bit_count()
        g = a + b
        early_peak = max(early_peak, abs(f))
        u, v = m[i]
        r, s = m[j]
        key = (abs(f) - abs(u) - abs(r), abs(f), -max(abs(u), abs(r)), -i, -j)
        if win is None or key > win:
            win = key
        hits = min(abs(a), abs(b)) >= 7 and a * b > 0
        halves += int(hits)
        if abs(g) >= 13:
            any_check += int(late <= 6)
            if (
                abs(f) >= 7
                and f * g > 0
                and max(abs(u), abs(r)) <= 3
                and max(abs(v), abs(s)) <= 6
            ):
                two += 1
                whole += int(early <= 3 and late <= 6)
    return dict(
        retained=len(pos),
        pairs=len(pos) * (len(pos) - 1) // 2,
        pilot_peak=early / 64,
        check_peak=late / 128,
        left=-win[3],
        right=-win[4],
        repeat_pairs=two,
        hidden_pairs=whole,
        check_any=any_check,
        pairs_10=halves,
        pair_max_gains=high,
        any_different=(switches >> start).bit_count(),
        action="site" if early > 3 else "pair" if early_peak >= 7 else "defer",
    )


def recount_tail(panel, gate, diag):
    extra = {}
    for r in rows("extra.csv.gz", HERE):
        grid = list(panel[r["window"]]["WT"])
        n = int(r["n"])
        binary = int.from_bytes(bytes.fromhex(r["calls"]), "little")
        line = f"{binary:0{len(grid) * n}b}"[::-1]
        extra[r["window"], r["version"]] = (n, line)
    total = Counter()
    for (w, tag), (n, other) in extra.items():
        if tag == "WT":
            continue
        orig = extra[w, "WT"][1]
        key = w + "-" + tag
        grid = list(panel[w]["WT"])
        a, b = (grid.index(int(gate[key][field])) for field in ("at", "other"))
        row = diag[key]
        for version, bits in (("wt", orig), ("alt", other)):
            val = Counter(
                i + j
                for i, j in zip(
                    bits[a :: len(grid)][:n], bits[b :: len(grid)][:n], strict=True
                )
            )
            for k in ("00", "01", "10", "11"):
                ensure(
                    int(row[version + "_" + k]) == val[k], key + " extra " + version + k
                )
        if row["selected"] == "1":
            total["available"] += 1
            net = sum(
                int(row["alt_" + cell]) - int(row["wt_" + cell])
                for cell in ("00", "11")
            )
            total["extra"] += int(10 * net * int(row["direction"]) >= n)
        total["draws"] += n
    return total


def main():
    panel = unpack()
    primary = {r["edit"]: r for r in rows("primary.csv")}
    gate = {r["edit"]: r for r in rows("gates.csv")}
    lim = {r["edit"]: r for r in rows("limits.csv")}
    choices = {r["edit"]: r for r in rows("triage.csv")}
    diag = {r["edit"]: r for r in rows("diagnosis.csv") if r["part"] == "extra"}
    counts = Counter()
    for w, z in panel.items():
        for tag, y in z.items():
            if tag == "WT":
                continue
            key = w + "-" + tag
            record = primary[key] | gate[key] | lim[key]
            start = 48 if w in ("R00", "R01") else 0
            ensure(int(record["bound_draws"]) == 192 - start, key)
            stats = recount(z["WT"], y, tag, start)
            action = stats.pop("action")
            for name, value in stats.items():
                ensure(float(record[name]) == value, key + " " + name)
            decided = choices[key]["decision"]
            ensure(
                action == ("defer" if decided == "audit" else decided), key + " pilot"
            )
            counts["edits"] += 1
            counts["pairs"] += stats["pairs"]
            counts["two"] += int(stats["repeat_pairs"] > 0)
            counts["whole"] += int(stats["hidden_pairs"] > 0)
            counts["flagged"] += int(stats["pairs_10"] > 0)
            counts["site_found"] += int(action == "site" and stats["pairs_10"] > 0)
            counts["combo_found"] += int(action != "defer" and stats["pairs_10"] > 0)
    counts.update(recount_tail(panel, gate, diag))
    ensure(
        counts
        == Counter(
            edits=790,
            pairs=2766818,
            two=5,
            whole=0,
            flagged=118,
            site_found=117,
            combo_found=118,
            available=44,
            extra=22,
            draws=64640,
        ),
        "summary",
    )
    print(
        "Independent bit-count check passed for all 790 edits, 2,766,818 pairs and 102 deeper comparisons."
    )


if __name__ == "__main__":
    main()
