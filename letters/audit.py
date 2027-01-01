"""Reconcile the public map with an independent count replay and all additional checks."""

import argparse
from collections import Counter

from footprint_atlas import letters as v, rank_grid, store, web
from patches.tables import data, require
from .terminal import PATH, read
from .recount import OUT, BLOCKS


def check(doc):
    require(
        len(doc["rows"]) == 505 and doc["skipped_multiple"] == 48,
        "Incorrect edit inventory",
    )
    require(
        sum(len(r["versions"]) - 1 for r in doc["rows"]) == 742,
        "Number of single edits",
    )
    require(
        doc["source"] == "predicted"
        and doc["batches"] == list(BLOCKS)
        and doc["points"] == 10
        and doc["batch_size"] == 64
        and doc["guard"] == 5
        and not doc["shared"],
        "Archive settings changed",
    )
    cases = {(r["window"], int(r["site"])): r for r in doc["rows"]}
    require(len(cases) == 505, "Repeated position")
    require(
        Counter(r["status"] for r in cases.values())
        == {"single": 310, "weak": 145, "failed": 47, "repeated": 3},
        "Screen summary",
    )
    expected = list(data(OUT / "positions.csv"))
    require(
        len(expected) == 195 and sum(int(s["pairs"]) for s in expected) == 675870,
        "Screen size",
    )
    for s in expected:
        r = cases[s["window"], int(s["site"])]
        require(
            r["lead"] == [int(s["left"]), int(s["right"])]
            and r["contrast"] == [s["first"], s["other"]],
            "Pilot choices differ",
        )
        require(
            len(r["sites"]) == int(s["sites"])
            and r["pairs"] == int(s["pairs"])
            and len(r["versions"]) == int(s["versions"]),
            "Search support",
        )
        require(
            (r["status"] in ("failed", "repeated")) == bool(int(s["nominated"]))
            and (r["status"] == "repeated") == bool(int(s["repeated"])),
            "Search result",
        )
        rank = (
            [int(s[k]) for k in ("rank_left", "rank_right")] if s["rank_left"] else None
        )
        require(r["rank_lead"] == rank, "Rank choices differ")
        ix = v.locate(r, r["lead"])
        for name in BLOCKS:
            fs = r["blocks"][name]
            a, b = [v.table(fs[r["versions"].index(t)], *ix) for t in r["contrast"]]
            require(
                v.difference(a, b)[0] * 64 == int(s[name]), "Screen contrast changed"
            )
            for stat in ("pair", "extra", "new"):
                require(
                    r["rank"][name][stat] == int(s[name + "_" + stat]),
                    "Rank test changed",
                )
            require(r["rank"][name]["valid"] == r["pairs"], "Incomplete archive")
            if rank:
                q = rank_grid.fit([v.table(f, *v.locate(r, rank)) for f in fs])
                require(
                    q.pair * 256 == int(s[name + "_two"])
                    and q.shared * 256 == int(s[name + "_shared"]),
                    "Rank fit differs",
                )
    reserve = data(OUT / "reserve.csv")
    require(len(reserve) == 195, "Reserve file length")
    for s in reserve:
        r = cases[s["window"], int(s["site"])]
        m = r["reserve"]
        require(
            m["available"] == [int(s[k + "_rows"]) for k in ("wt", "first", "other")]
            and m["n"] == int(s["matched"]),
            "Additional availability differs",
        )
        if not m["n"]:
            continue
        for k, h in zip(("wt", "first", "other"), v.additional(r), strict=True):
            require(
                h == tuple(int(s[k + x]) for x in v.KEYS[:4]), "Extra counts differ"
            )
        for i, hs in enumerate(m["halves"], 1):
            for k, h in zip(("first", "other"), hs[1:], strict=True):
                require(
                    h[0] + h[3] == int(s[k + "_half" + str(i)]), "Extra half differs"
                )
    seen = Counter()
    for s in data(OUT / "extra.csv"):
        r = cases[s["window"], int(s["site"])]
        ix = v.locate(r, [int(s["left"]), int(s["right"])])
        fit = rank_grid.fit([v.table(f, *ix) for f in r["blocks"][s["batch"]]])
        require(
            fit.extra > 0
            and fit.pair * 256 == int(s["two"])
            and fit.shared * 256 == int(s["shared"]),
            "Spurious extra rank error",
        )
        seen[s["window"], s["site"], *ix] += 1
    require(Counter(seen.values()) == {1: 794, 2: 3}, "Check the table of extra errors")
    print(
        "Map agrees with the independent replay at all 195 positions and 800 extra errors."
    )


def normalized(doc):
    """A different zlib encoder can use different bytes for the same count array."""
    import hashlib

    def digest(frame):
        m = len(frame["ones"])
        size = (4 if any(frame["missing"]) else 1) * frame["width"] * m * (m - 1) // 2
        return dict(
            frame, cells=hashlib.sha256(v.expand(frame["cells"], size)).hexdigest()
        )

    return dict(
        doc,
        reference={
            k: dict(z, frame=digest(z["frame"])) for k, z in doc["reference"].items()
        },
        rows=[
            dict(
                r, blocks={b: [digest(f) for f in fs] for b, fs in r["blocks"].items()}
            )
            if r.get("blocks")
            else r
            for r in doc["rows"]
        ],
    )


def run(rebuild=False, write=False):
    if rebuild or write:
        from footprint_atlas import data, letter_scan

        result = letter_scan.screen(data.checked(data.files("archive"), "predicted"))
        if write:
            check(result)
            PATH.write_text(
                web.render(store.encode(result), "letters"), encoding="utf-8"
            )
    doc = read()
    require(
        PATH.read_text(encoding="utf-8") == web.render(store.encode(doc), "letters"),
        "Stale explorer assets",
    )
    check(doc)
    if rebuild:
        require(
            normalized(result) == normalized(doc), "Rebuilt full pair report differs"
        )
        print("Every compressed count table agrees with a fresh archive scan.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--rebuild", action="store_true")
    run(**vars(parser.parse_args()))
