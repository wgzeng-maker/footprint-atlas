"""Read a certificate and independently compare every full pair table."""

from collections import Counter
import csv
from itertools import combinations
from math import comb

from .study import inputs, matrix, coordinates, OUT, q


def read(filename):
    with (OUT / (filename + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def key(r):
    return r["window"] + "-" + r["tag"]


def ints(field):
    return tuple(int(t) for t in field.split("|"))


def replace(rows, move):
    rest = Counter(rows)
    rest.subtract(move.rows)
    if min(rest.values()) < 0:
        raise ValueError("These molecules are absent")
    return [*rest.elements(), *move.alternative()]


def tables(rows, p):
    # All four cells for a binary pair or all nine with a missing category.
    columns = list(zip(*(q.unpack(t, p) for t in rows), strict=True))
    return [Counter(zip(a, b, strict=True)) for a, b in combinations(columns, 2)]


def confirm(r):
    """Construct the full hypothetical sample and check every pair from scratch."""
    if not int(r["sets"]):
        raise ValueError("No four-row proof for this version")
    draws, measured = inputs()
    name = r["window"]
    sites = coordinates(draws[name])
    p = len(sites)
    rows = matrix(draws, measured, name, r["tag"], sites)
    wt = matrix(draws, measured, name, "WT", sites)
    three = tuple(sites.index(int(r[k])) for k in "xyz")
    matches = [
        m
        for m in q.moves(rows, p)
        if tuple(sites[i] for i in q.positions(m.change)) == ints(r["flip"])
    ]
    for m in matches:
        after = replace(rows, m)
        if q.histogram(after, p, three) == ints(r["alternative"]):
            break
    else:
        raise ValueError("Rearrangement unavailable")
    if tables(rows, p) != tables(after, p) or q.histogram(rows, p, three) != ints(
        r["actual"]
    ):
        raise ValueError("Pair tables differ or three-site counts disagree")
    idx = sorted(set(three) | set(q.positions(m.change)))
    x, y, z = [sites[i] for i in three]

    def panel(a):
        return [
            ("".join(str((t >> j) & 1) for j in idx), (t & ((1 << p) - 1)).bit_count())
            for t in a
        ]

    return dict(
        x=x,
        y=y,
        z=z,
        labels=[sites[i] for i in idx],
        before=panel(m.rows),
        after=panel(m.alternative()),
        balanced=bool(m.balanced),
        counts=(q.histogram(wt, p, three), ints(r["actual"]), ints(r["alternative"])),
    )


def summary():
    print("CAN A COMPLETE PAIR NETWORK MISS A THREE-SITE PATTERN?")
    print("Each row below counts whole tables with at least one example.")
    print("Keep every missing entry in place and every pair count fixed.\n")
    six = read("six")
    four = read("matrices")
    print("                            Tables  Four rows   Six-row family   Either")
    for title, kind in (
        ("Measured originals", "measured"),
        ("Predicted originals", "original"),
        ("Predicted edits", "edited"),
    ):
        n = sum(r["source"] == kind for r in four)
        a, b = (
            {key(r) for r in data if r["source"] == kind and int(r["sets"])}
            for data in (four, six)
        )
        print(
            f"  {title:<25} {n:4}      {len(a):4}           {len(b):4}      {len(a | b):4}"
        )
    picked = read("paired")
    hits = {key(r) for r in picked if int(r["sets"])} | {
        key(r) for r in six if int(r["anchored"] or 0)
    }
    print(
        f"\nPreviously chosen pairs with an example   {len(hits)} of {sum(int(r['selected']) for r in picked)}"
    )
    print("Four-row examples   " + ", ".join(key(r) for r in four if int(r["sets"])))
    print("No example leaves other rearrangements open. No transition is implied.")
    print("Try  python3 -S review.py quartets W22-G850C")


def show(edit=None):
    if edit is None:
        summary()
        return
    r = next((r for r in read("matrices") if key(r) == edit), None)
    if not r:
        raise ValueError(
            "Use a saved single edit such as W22-G850C, W28-WT or W22-observed"
        )
    p = int(r["sites"])
    label = "MEASURED ORIGINAL" if r["source"] == "measured" else "MODEL PREDICTION"
    print(f"{label}    {edit}    {p} sites, {comb(p, 2):,} pairs, {r['rows']} rows")
    six = next(z for z in read("six") if key(z) == edit)
    print(f"Four-row examples   {r['sets']}     Six-row family   {six['sets']}")
    group = [t for t in read("anchors") if t["edit"] == edit]
    if group:
        t = group[0]
        print(
            f"\nThe six-row change also affects the earlier group at {t['first']} and {t['second']}."
        )
        print(
            f"Group calls {t['x']}{t['y']}. Third-site protected counts in that group."
        )
        print("Third site      Original       Edited      Alternative")
        for t in group:
            counts = [
                t["original_pos"] + "/" + t["original_n"],
                t["edited_pos"] + "/" + t["edited_n"],
                t["alternative_pos"] + "/" + t["edited_n"],
            ]
            print(f"{t['third']:>9}" + "".join(f"{a:>14}" for a in counts))
        print("\nSeparate four-row illustration")
    if not int(r["sets"]):
        print("No four-row example. Larger rearrangements could still exist.")
        if int(six["sets"]):
            print("Six-row example at", six["positions"])
            print("Actual       ", six["actual"])
            print("Alternative  ", six["alternative"])
        return
    data = confirm(r)
    x, y, z = [data[k] for k in "xyz"]
    print(f"\nGroup by {x} and {y}. Within each group, how often is {z} protected?")
    print("1 = protected. 0 = accessible. Each rate uses the whole sample.\n")
    print("Group        Original DNA        Saved table        Same pairs")
    for i in range(4):

        def cell(h):
            a, b = h[i * 2 : i * 2 + 2]
            return f"{b}/{a + b} ({b / (a + b):.1%})" if a + b else "no calls"

        print(f"  {i:02b}   " + "".join(f"{cell(h):>18}" for h in data["counts"]))
    print(f"\nVerified {comb(p, 2):,} identical pair tables on the full sample.")
    if data["balanced"]:
        print("Each molecule keeps its total number of protected sites.")
    if len(data["labels"]) <= 8:
        grid = "".join(f"{t:>5}" for t in data["labels"])
        print("\nOnly the four affected draws at selected sites. Total uses all sites.")
        print("       " + grid + "  Total")
        for j, (a, b) in enumerate(zip(data["before"], data["after"], strict=True), 1):
            for tag, (calls, total) in (("old", a), ("new", b)):
                print(
                    f" {j} {tag} " + "".join(f"{t:>5}" for t in calls) + f"{total:>6}"
                )
    else:
        print("Sites exchanged   " + r["flip"].replace("|", " "))
    print("The alternative is a mathematical example, never a second experiment.")
    print("This illustration was picked after seeing the tables.")


if __name__ == "__main__":
    summary()
