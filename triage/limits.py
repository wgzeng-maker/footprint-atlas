"""What can be guaranteed about flags on sequences never followed? See LIMITS.md."""

from collections import Counter
from itertools import combinations
import argparse

from .flags import OUT, data, emit, require, unpack, MASK


def room(u, v, n):
    """Largest change, with the same sign in both batches, from free binary calls."""
    require(0 <= u <= n and 0 <= v <= n and n > 0, "Invalid agreement")
    return max(min(u, v), n - max(u, v))


def witness(panel, position):
    """Only original calls enter the witness. The three smallest retained sites suffice."""
    places = sorted(i for i in panel["WT"] if abs(i - position) > 5)[:3]
    require(len(places) == 3, "Need three retained sites")
    possible = []
    for i, j in combinations(places, 2):
        different = panel["WT"][i] ^ panel["WT"][j]
        u, v = (64 - ((different >> k) & MASK).bit_count() for k in (64, 128))
        size = room(u, v, 64)
        agree = int(64 - max(u, v) > min(u, v))
        possible.append((-size, i, j, u, v, agree))
    size, i, j, u, v, agree = min(possible)
    require(
        -size >= 22 and min(abs(64 * agree - z) for z in (u, v)) == -size,
        "No simultaneous witness",
    )
    return dict(left=i, right=j, original_b=u, original_c=v, equal=agree, minimum=-size)


def run(write=False):
    panel = unpack()
    groups = {}
    pilots = {r["edit"]: r for r in data(OUT / "pilots.csv")}
    for r in data(OUT / "decisions.csv"):
        if r["loss_regions"] == "1":
            continue
        z = pilots[r["edit"]]
        w, p = z["window"], int(z["offset"])
        groups.setdefault((w, p), Counter()).update(
            deferred=1, untried=int(z["first"] == "0")
        )
    records = [
        dict(
            window=w,
            site=p,
            deferred=s["deferred"],
            untried=s["untried"],
            **witness(panel[w], p),
        )
        for (w, p), s in sorted(groups.items())
    ]
    require(
        len(records) == 100
        and sum(r["deferred"] for r in records) == 216
        and sum(r["untried"] for r in records) == 116,
        "Wrong deferred set",
    )
    emit("witnesses.csv", records, write, OUT)
    print(
        "Every deferred group has a construction with both changes at least",
        min(r["minimum"] for r in records),
        "of 64.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
