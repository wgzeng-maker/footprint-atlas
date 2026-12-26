"""Three distinct roles for existing simulation draws, without changing the selected pair."""

import argparse
from itertools import product
from patches.tables import data, emit, require
from . import audit, predict


def rows():
    pairs = {}
    for r in data(audit.OUT / "checks.csv.gz"):
        key = r["minimum"], r["edit"]
        z = pairs.setdefault(key, {})
        require(r["block"] not in z, "Repeated block")
        z[r["block"]] = r
    for group in pairs.values():
        if len(group) != 2:
            continue
        for source, target in [("second", "third"), ("third", "second")]:
            chosen = group[target]
            partner = group[source]
            for k in ("window", "edit", "left", "right", "minimum"):
                require(chosen[k] == partner[k], "Different target pair")
            x, y, a, b = [
                tuple(map(int, z[v].split("|")))
                for z in (partner, chosen)
                for v in ("wt", "alt")
            ]
            require(
                all(len(h) == 4 and sum(h) == 64 for h in (x, y, a, b)),
                "Incomplete rows",
            )
            actual = predict.conditional(b) - predict.conditional(a)
            require(abs(actual - float(chosen["target"])) < 5.01e-11, "Target differs")
            yield dict(
                window=chosen["window"],
                edit=chosen["edit"],
                left=chosen["left"],
                right=chosen["right"],
                minimum=int(chosen["minimum"]),
                block=target,
                source_block=source,
                target=actual,
                **predict.forecasts(x, y, a, b),
            )


def summary(z):
    for m, part, unit in product(audit.MINIMUM, predict.VIEWS, ("edits", "windows")):
        h = [
            r
            for r in z
            if (part == "all" or r["window"][0] == part) and r["minimum"] == m
        ]
        for result in predict.score(h, predict.MODELS, unit, "edits"):
            yield dict(panel=part, minimum=m, **result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    z = list(rows())
    emit("separate.csv.gz", predict.packed(z), a.write, audit.OUT)
    emit("separate.csv", summary(z), a.write, audit.OUT)


if __name__ == "__main__":
    main()
