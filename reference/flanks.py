"""Recount what same-molecule information adds beyond two flank percentages."""

import argparse
import csv
import io
from pathlib import Path

if __package__:
    from .flow import unmatched
else:
    from flow import unmatched


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reference/results"
STATES = ("LL", "LH", "HL", "HH")


def rows(file):
    with file.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def side_range(hist, side):
    """Project the allowed labels on one side by spelling out the state names."""
    lo = hi = 0
    for bits, count in enumerate(hist):
        if not count:
            continue
        allowed = [s for i, s in enumerate(STATES) if bits & (1 << i)]
        require(bool(allowed), "Empty group set")
        lo += count * all(s[side] == "H" for s in allowed)
        hi += count * any(s[side] == "H" for s in allowed)
    return lo, hi


def compare(edit, scope, original, alternative, expected):
    """All comparisons have equal sample sizes here. Count in row units."""
    n = sum(original)
    require(n == sum(alternative) and n > 0, "Inconsistent sample totals")
    joint, rest = divmod(unmatched(alternative, original), n)
    require(
        not rest and abs(joint / n - float(expected)) < 1e-10, "Group distance mismatch"
    )
    sides = []
    for i in (0, 1):
        a, b = side_range(original, i)
        c, d = side_range(alternative, i)
        sides.append(max(0, a - d, c - b))
    separate = max(sides)
    require(0 <= separate <= joint <= n, "Invalid comparison")
    return dict(
        edit=edit,
        window=edit.split("-", 1)[0],
        scope=scope,
        units=n,
        left=sides[0],
        right=sides[1],
        joint=joint,
        gain=joint - separate,
        crosses_10=(10 * separate < n <= 10 * joint),
    )


def unpack(row, key):
    counts = [0] + list(map(int, row[key].split("|")))
    require(len(counts) == 16 and min(counts) >= 0, "Invalid histogram")
    return counts


def complete(patterns, key):
    h = [0] * 16
    for i, label in enumerate(STATES):
        h[1 << i] = int(patterns[label][key])
    require(sum(h) == 128, "Incomplete later draws")
    return h


def calculate():
    original = {}
    for row in rows(ROOT / "variants/results/default/patterns.csv"):
        states = original.setdefault(row["region"], {})
        require(row["state"] not in states, "Duplicate label")
        states[row["state"]] = row
    all_rows = {
        x["edit"]: x
        for x in rows(OUT / "masks.csv")
        if x["setting"] == "default" and x["status"] == "available"
    }
    subset = {x["edit"]: x for x in rows(OUT / "spanning.csv")}
    extra = {
        x["edit"]: x
        for x in rows(OUT / "repeat.csv")
        if x["masks"] == "all" and x["status"] == "available"
    }
    require(
        len(original) == 719 and original.keys() == all_rows.keys() == subset.keys(),
        "Unmatched panels",
    )
    records = []
    for edit, obs in sorted(original.items()):
        main, part = all_rows[edit], subset[edit]
        raw = compare(
            edit,
            "complete",
            complete(obs, "ref"),
            complete(obs, "alt"),
            main["complete"],
        )
        if edit in extra:
            raw.update(
                extra_draws=int(extra[edit]["rows"]),
                extra_joint=extra[edit]["extra_complete"],
            )
        records.append(raw)
        records.append(
            compare(edit, "all", unpack(main, "wt"), unpack(main, "alt"), main["low"])
        )
        if part["status"] == "available":
            records.append(
                compare(
                    edit,
                    "bracketed",
                    unpack(part, "wt"),
                    unpack(part, "alt"),
                    part["bracketed_low"],
                )
            )
    comparable = {r["edit"] for r in records if r["scope"] == "bracketed"}
    require(len(comparable) == 510, "Different subset size")
    totals = []
    for scope in ("complete", "all", "bracketed"):
        sample = [r for r in records if r["scope"] == scope]
        for panel in ["eligible", "matched"] if scope != "bracketed" else ["matched"]:
            chosen = [
                r for r in sample if panel == "eligible" or r["edit"] in comparable
            ]
            for cutoff in (5, 10, 15):
                passed = [r for r in chosen if r["joint"] * 100 >= cutoff * r["units"]]
                new = [
                    r
                    for r in passed
                    if max(r["left"], r["right"]) * 100 < cutoff * r["units"]
                ]
                if cutoff == 10:
                    require(
                        new == [r for r in chosen if r["crosses_10"]], "Cutoff mismatch"
                    )
                totals.append(
                    dict(
                        scope=scope,
                        panel=panel,
                        threshold=cutoff,
                        eligible=len(chosen),
                        positive_gain=sum(r["gain"] > 0 for r in chosen),
                        separate=len(passed) - len(new),
                        joint=len(passed),
                        crossing=len(new),
                        windows_crossing=len({r["window"] for r in new}),
                    )
                )
    return records, totals


def save(name, items, write):
    out = io.StringIO(newline="")
    fields = list(dict.fromkeys(k for row in items for k in row))
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(items)
    path = OUT / (name + ".csv")
    expected = out.getvalue().encode()
    if write:
        path.write_bytes(expected)
    require(path.read_bytes() == expected, "Different results for " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    records, totals = calculate()
    save("flanks", records, args.write)
    save("flank_summary", totals, args.write)
    for row in totals:
        if row["threshold"] == 10:
            print(
                row["scope"],
                row["panel"],
                row["eligible"],
                "edits,",
                row["separate"],
                "reach 10 points with separate flank frequencies,",
                row["joint"],
                "using joint frequencies.",
            )
    cases = [
        r
        for r in records
        if r["scope"] == "complete" and r["crosses_10"] and "extra_joint" in r
    ]
    print(
        len(cases),
        "extra checks of complete predictions,",
        sum(float(r["extra_joint"]) >= 0.1 for r in cases),
        "still reach 10 points.",
    )


if __name__ == "__main__":
    main()
