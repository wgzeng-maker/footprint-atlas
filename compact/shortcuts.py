"""Compare preselected higher-coverage alternatives at the same original sign."""

import argparse
from triage.direct import extras
from triage.flags import require, data, emit, unpack, OUT as TRIAGE
from .extra import further, again
from .study import OUT


def compare():
    pool = extras(unpack())
    values = {
        (r["edit"], int(r["left"]), int(r["right"])): (int(r["b"]), int(r["c"]))
        for r in data(TRIAGE / "pairs.csv.gz")
    }
    for r in data(OUT / "readable_pairs.csv"):
        if int(r["chosen"]) == int(r["full"]):
            continue
        t = r["edit"]
        w, k = t.split("-")
        s = int(r["sign"])
        item = dict(window=w, edit=t, sign=s)
        for z in ("chosen", "full"):
            p = int(r[z + "_i"]), int(r[z + "_j"])
            b, c = values[t, *p]
            g = further(pool, w, k, *p)
            n, h, j = g or ("", "", "")
            require("n" not in item or item["n"] == n, "Mismatched coverage comparison")
            item["n"] = n
            item[z + "_b"] = b
            item[z + "_c"] = c
            item[z + "_half1"] = h
            item[z + "_half2"] = j
            item[z + "_pooled"], item[z + "_halves"] = again(g, s)
        yield item


def run(write=False):
    rows = list(compare())
    require(len(rows) == 60, "Expected all coverage alerts")
    out = []
    for w in ["all", *sorted({r["window"] for r in rows})]:
        sub = [r for r in rows if w == "all" or w == r["window"]]
        for key in ("pooled", "halves"):
            x = [(r["chosen_" + key], r["full_" + key]) for r in sub if r["n"]]
            out.append(
                dict(
                    window=w,
                    scope=key,
                    alerts=len(sub),
                    checked=len(x),
                    both=x.count((1, 1)),
                    shown_only=x.count((1, 0)),
                    more_readable_only=x.count((0, 1)),
                    neither=x.count((0, 0)),
                )
            )
    emit("shortcut_pairs.csv", rows, write, OUT)
    emit("shortcuts.csv", out, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
