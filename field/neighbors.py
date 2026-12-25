"""Look for technical fragility at the three selected sites. Exploratory only."""

import argparse
from pathlib import Path
import sys
import numpy as np

from run import HERE, RESULTS, decode, encode
from signals import check, divide


def examples():
    nominations = decode((RESULTS / "nominated.csv").read_bytes())
    outcomes = decode((RESULTS / "local.csv").read_bytes())
    for r, t in zip(nominations, outcomes, strict=True):
        if t["passes"] == "True" and t["question"] == "site":
            yield r


def table(x):
    return tuple(int(i) for i in np.bincount(x[x >= 0], minlength=2)) + (0, 0)


def compute(cache):
    sys.path.insert(0, str(HERE.parent / "fiber"))
    from panel import select
    from extract import readback
    from forecast import D

    variants = []
    context = []
    for ex in examples():
        name = ex["region"]
        x = readback(cache, name)
        _, item = select(x)
        versions, rev = item["version"], item["rev"]
        split = divide(versions, rev, item["keys"])
        index = {r: i for i, r in enumerate(x["keys"])}
        original = np.array([index[k] for k in item["keys"]])
        check(
            np.array_equal(x["version"][original], versions)
            and np.array_equal(x["rev"][original], rev),
            "Alignment mismatch",
        )
        held = original[np.concatenate(split.forward + split.reverse)]
        pilot = original[np.concatenate(split.pilot)]
        focal = 512 + int(ex["left"])
        d = np.abs(np.arange(1024) - focal)
        calls = x["calls"]
        targets = np.array([u in "AT" for u in str(x["sequence"])[512:1536]]) & (D > 32)
        unambiguous = x["version"] >= 0
        unambiguous[pilot] = False
        complete = (calls[:, targets & (d <= 32)] >= 0).all(1)
        for tag, rows in [
            ("held", held),
            ("mapq60", held[x["mapq"][held] >= 60]),
            ("complete32", held[complete[held]]),
            ("base_only", np.flatnonzero(unambiguous)),
        ]:
            check(not np.intersect1d(pilot, rows).size, "A pilot row leaked")
            for strand, word in enumerate(("forward", "reverse")):
                for v, code in enumerate(("wt", "alt")):
                    use = rows[(x["version"][rows] == v) & (x["rev"][rows] == strand)]
                    tally = table(calls[use, focal])
                    if tag == "held":
                        check(
                            "|".join(map(str, tally)) == ex[word + "_" + code],
                            "Different focal measurement",
                        )
                    variants.append(
                        dict(
                            region=name,
                            filter=tag,
                            side=word,
                            version=code,
                            accessible=tally[0],
                            protected=tally[1],
                            missing=len(use) - sum(tally),
                        )
                    )
        agreed = targets & (calls[held] >= 0).all(0)
        for band, mask in [
            ("site", d == 0),
            ("1-15", (d >= 1) & (d <= 15)),
            ("16-64", (d >= 16) & (d <= 64)),
            ("65+", d >= 65),
        ]:
            valid = agreed & mask
            out = dict(
                region=name,
                distance=band,
                targets=int((targets & mask).sum()),
                complete=int(valid.sum()),
            )
            for word, side in (("forward", split.forward), ("reverse", split.reverse)):
                a, b = (calls[original[q]][:, valid] for q in side)
                out[word] = float(b.mean() - a.mean()) if valid.any() else ""
            out["difference"] = (
                (out["forward"] + out["reverse"]) / 2 if valid.any() else ""
            )
            context.append(out)
    return {"quality": variants, "neighbors": context}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out and not args.cache:
        p.error("Need original data to write new tables")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    if args.cache:
        for name, rows in compute(args.cache).items():
            path = (args.out or RESULTS) / (name + ".csv")
            if args.out:
                path.write_bytes(encode(rows))
            else:
                check(path.read_bytes() == encode(rows), "Changed local evidence")
    rows = decode(((args.out or RESULTS) / "quality.csv").read_bytes())
    ex = {r["region"]: r for r in examples()}
    check(len(ex) == 3 and len(rows) == 48, "Unexpected number of quality checks")
    for r in rows:
        if r["filter"] == "held":
            cells = "|".join([r["accessible"], r["protected"], "0", "0"])
            check(
                cells == ex[r["region"]][r["side"] + "_" + r["version"]], "Wrong cells"
            )
    neighbors = decode(((args.out or RESULTS) / "neighbors.csv").read_bytes())
    check(len(neighbors) == 12, "Missing contexts")
    for r in neighbors:
        check(int(r["complete"]) <= int(r["targets"]), "Impossible support")
        if r["difference"]:
            check(
                abs(
                    (float(r["forward"]) + float(r["reverse"])) / 2
                    - float(r["difference"])
                )
                < 1e-12,
                "Wrong mean",
            )
    print(encode(neighbors).decode().strip())


if __name__ == "__main__":
    main()
