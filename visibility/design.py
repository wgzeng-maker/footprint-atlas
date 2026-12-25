"""Reconstruct the R00–R09 single-edit selection without generating edited molecules."""

from collections import defaultdict

from records_io import INPUT, OUTPUT, check, dual, read_csv, write_csv

HEADER = (
    "window version included edited_target lost gained changed_route "
    "reference_rows interrupted_rows unresolved_rows joined_breaks"
)


def panel():
    """All single edits originally considered in ten motif-pair windows."""
    regions = {}
    simulated = set()
    for row in read_csv(INPUT / "screen.csv.gz"):
        w, v = row["window"], row["version"]
        if w.startswith("R") and "+" not in v:
            check(
                regions.setdefault(w, row["region"]) == row["region"], "Region mismatch"
            )
            simulated.add((w, v))
    records = list(read_csv(INPUT / "design.csv.gz"))
    seen = set()
    possible = defaultdict(set)
    kept = set()
    for row in records:
        w, v = row["window"], row["version"]
        check((w, v) not in seen and row["included"] in ("0", "1"), "Bad design")
        seen.add((w, v))
        if row["included"] == "1":
            kept.add((w, v))
        possible[w, int(v[1:-1]), v[0]].add(v[-1])
    check(set(regions) == {f"R{i:02d}" for i in range(10)}, "Windows changed")
    check(kept == simulated and len(kept) == 439, "Screen and design disagree")
    check(len(possible) == 245 and len(records) == 735, "Wrong design size")
    for (w, p, base), variants in possible.items():
        check(
            w in regions and variants == set("ACGT") - {base},
            "Incomplete single-edit series",
        )
    return regions, records


def recount():
    """Check the retained, gained and lost sites without the NumPy reader."""
    regions, edits = panel()
    seqs = {
        r["region"]: r["context"]
        for r in read_csv(INPUT / "contexts.csv.gz")
        if r["region"] in regions.values()
    }
    result = list(read_csv(OUTPUT / "design.csv"))
    check(len(result) == len(edits), "Wrong design result size")
    for row, entry in zip(edits, result, strict=True):
        w, v = row["window"], row["version"]
        check(all(entry[k] == row[k] for k in row), "Wrong design index")
        p = int(v[1:-1])
        s = seqs[regions[w]]
        i = p - 510
        check(512 <= p < 1536 and s[i] == v[0], "Reference mismatch")
        t = s[:i] + v[-1] + s[i + 1 :]
        old, new = [
            {
                j + 510
                for j in range(i - 1, i + 2)
                if 2 <= j < len(s) - 2 and dual(x[j - 1 : j + 2])
            }
            for x in (s, t)
        ]
        check((old == new) == bool(int(row["included"])), "Unexpected exclusion")
        check(old - new == unpack(entry["lost"]), "Lost positions mismatch")
        check(new - old == unpack(entry["gained"]), "New positions mismatch")
        check((p in old) == bool(int(entry["edited_target"])), "Target mismatch")


def unpack(cells):
    return {int(p) for p in cells.split("|") if p}


def pack(positions):
    return "|".join(map(str, sorted(positions)))


def analyze(dest):
    from audit import inspect_side
    from long_reads import DATA, GROUPS, read
    from predictions import targets

    regions, edits = panel()
    seqs = {
        r["region"]: r["context"]
        for r in read_csv(INPUT / "contexts.csv.gz")
        if r["region"] in regions.values()
    }
    windows = {
        w.key: w for g in GROUPS for w in read(DATA / (g + ".bin.gz")) if w.key in seqs
    }
    expected = defaultdict(int)
    for row in read_csv(dest / "ont_events.csv.gz"):
        if row["region"] in seqs:
            expected[row["region"], int(row["edit_position"])] += int(row["joined"])

    rows = []
    # Reuse work when several substitutions cause identical filters on one window.
    cache = {}
    for entry in edits:
        name, edit = entry["window"], entry["version"]
        region = regions[name]
        window, seq = windows[region], seqs[region]
        p = int(edit[1:-1])
        i = p - 510
        check(512 <= p < 1536 and seq[i] == edit[0], "Reference mismatch")
        a = targets(seq)
        b = targets(seq[:i] + edit[-1] + seq[i + 1 :])
        check(tuple(a) == tuple(window.p), "Unexpected measurement list")
        lost = a.keys() - b.keys()
        gain = b.keys() - a.keys()
        check(
            (not lost and not gain) == bool(int(entry["included"])),
            "Unexpected inclusion rule",
        )
        key = (name, tuple(sorted(lost)))
        if key not in cache:
            check(len(a.keys() & b.keys()) >= 3, "Too few retained sites")
            x = inspect_side(
                window.p, window.x, sorted(a.keys() & b.keys()), window.index
            )
            interrupted = {row for gap in x["intervals"] for row in gap["erased"]}
            unknown = {row for gap in x["intervals"] for row in gap["unresolved"]}
            joined = sum(t["joined"] for t in x["breaks"])
            cache[key] = len(interrupted), len(unknown), joined
        interrupted, unknown, joined = cache[key]
        check(
            expected[region, p] == joined, "Full-panel events disagree with local audit"
        )
        rows.append(
            (
                name,
                edit,
                entry["included"],
                int(p in a),
                pack(lost),
                pack(gain),
                pack(k for k in a.keys() & b.keys() if a[k] != b[k]),
                len(window.index),
                interrupted,
                unknown,
                joined,
            )
        )
    write_csv(dest / "design.csv", HEADER, rows)
