"""How well do the displayed changes forecast the same pairs on later draws?"""

from collections import defaultdict
from fractions import Fraction as F
import argparse

from footprint_atlas.compact_evidence import ranges, product
from triage.flags import data, emit, unpack, OUT as SOURCE
from triage.direct import counts, extras
from .study import OUT

FORECAST = ("zero", "independent", "paired", "halfway")
RECONSTRUCT = ("forced", "product")


def forecasts():
    archive = unpack()
    extra = extras(archive)
    selected = {
        (r["edit"], int(r["left"]), int(r["right"])) for r in data(OUT / "extra.csv")
    }
    for r in data(SOURCE / "pairs.csv.gz"):
        edit = r["edit"]
        w, tag = edit.split("-")
        if (w, tag) not in extra or (w, "WT") not in extra:
            continue
        left, right, s = int(r["left"]), int(r["right"]), 1 if int(r["b"]) > 0 else -1
        key = edit, left, right
        x, y = [counts(archive[w][v], left, right, 64, 128) for v in ("WT", tag)]
        n = min(extra[w, t][0] for t in ("WT", tag))
        a, b = [counts(extra[w, t][1], left, right, 0, n) for t in ("WT", tag)]
        paired = ranges(x, y)["paired"][0]
        independent = product(y) - product(x)
        observed = ranges(a, b)["paired"][0]
        lo, hi = ranges(a, b)["sites"]
        yield dict(
            window=w,
            edit=edit,
            shown=int(key in selected),
            hit=int(10 * s * observed >= 1),
            forced=int((lo if s == 1 else -hi) * 10 >= 1),
            product=int(10 * s * (product(b) - product(a)) >= 1),
            observed=observed,
            zero=F(0),
            independent=independent,
            paired=paired,
            halfway=(paired + independent) / 2,
        )


def average(vals):
    vals = list(vals)
    return sum(vals) / len(vals)


def errors(rows, level):
    out = dict(
        links=len(rows),
        windows=len({r["window"] for r in rows}),
        edits=len({r["edit"] for r in rows}),
    )
    for k in FORECAST:
        if level == "links":
            val = average((r[k] - r["observed"]) ** 2 for r in rows)
        else:
            groups = defaultdict(lambda: defaultdict(list))
            for r in rows:
                groups[r["window"]][r["edit"]].append((r[k] - r["observed"]) ** 2)
            val = average(
                average(average(g) for g in w.values()) for w in groups.values()
            )
        out[k] = f"{float(val * 10000):.8f}"
    return out


def run(write=False):
    table = list(forecasts())
    reconstruction = []
    scores = []
    for display in (1, 0):
        source = [r for r in table if not display or r["shown"]]
        for method in RECONSTRUCT:
            cells = dict(display_only=display, method=method, links=len(source))
            for k, x, y in (
                ("true_positive", 1, 1),
                ("false_positive", 0, 1),
                ("true_negative", 0, 0),
                ("false_negative", 1, 0),
            ):
                cells[k] = sum(r["hit"] == x and r[method] == y for r in source)
            reconstruction.append(cells)
        for level in ("links", "windows"):
            scores.append(
                dict(
                    display_only=display,
                    level=level,
                    only="",
                    omit="",
                    **errors(source, level),
                )
            )
        windows = sorted({r["window"] for r in source})
        for w in windows:
            for keep in (True, False):
                g = [r for r in source if (r["window"] == w) == keep]
                if g:
                    scores.append(
                        dict(
                            display_only=display,
                            level="windows",
                            only=w if keep else "",
                            omit=w if not keep else "",
                            **errors(g, "windows"),
                        )
                    )
    emit("forecast.csv", scores, write, OUT)
    emit("reconstruction.csv", reconstruction, write, OUT)
    for row in [*reconstruction, *scores[:2]]:
        print(*row.values())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
