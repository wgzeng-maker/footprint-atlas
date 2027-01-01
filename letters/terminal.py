"""Small, offline reader for the archive. Uses exactly the data in the browser map."""

import json
from pathlib import Path

from footprint_atlas import letters as v


PATH = Path(__file__).with_name("explore.html")


def read(path=PATH):
    raw = path.read_text(encoding="utf-8")
    key = '<script type="application/json" id="payload">'
    if raw.count(key) != 1:
        raise ValueError("Expected a single embedded dataset")
    data = json.loads(raw.split(key, 1)[1].split("</script>", 1)[0])
    if data.get("format") != v.FORMAT:
        raise ValueError("Unknown letter comparison")
    return data


def show(key=None, pair=None):
    doc = read()
    if not key:
        v.show(doc)
        print("\nTry    python3 -S review.py letters R01-923")
        return
    w, sep, p = key.upper().partition("-")
    if not sep:
        return v.show(doc, w, pair=pair)
    if not p.isdecimal():
        raise ValueError("Use a window and position such as R01-923")
    if pair:
        return v.show(doc, w, int(p), pair)
    r = v.select(doc, w, int(p))
    if not r.get("lead"):
        return v.show(doc, w, int(p))
    a, b = r["contrast"]
    print(f"SMFNet predictions    {w}    Edited base {p}    {a} vs {b}")
    print(
        f"Selected sites {r['lead'][0]} and {r['lead'][1]}    {r['pairs']:,} pairs searched"
    )
    print("Agreement means both accessible or both protected on one molecule.")
    print(f"\n{'Batch':<15} {'Original':>9} {a:>9} {b:>9}     {b} minus {a}")
    ix = v.locate(r, r["lead"])

    def counts(h):
        return f"{h[0] + h[3]}/{sum(h)}"

    def line(title, hs):
        print(
            f"{title:<15} "
            + " ".join(f"{counts(h):>9}" for h in hs)
            + "     "
            + v.delta_text(v.difference(*hs[1:]))
        )

    for name, title in zip(
        doc["batches"], ("First", "Check 1", "Check 2"), strict=True
    ):
        line(
            title,
            [
                v.table(r["blocks"][name][r["versions"].index(t)], *ix)
                for t in ("WT", a, b)
            ],
        )
    more = v.additional(r)
    if more:
        line("Extra draws", more)
    print(f"\n{v.LABELS[r['status']]} at the {doc['points']}-point cutoff.")
    if more:
        h = more[1:]
        print("With only the separate site rates for the extra draws, the")
        print(
            "difference could be "
            + v.delta_text(v.difference(*h, metric=v.separate))
            + "."
        )
        print("Extra draws were saved for a selected subset of predictions.")
    else:
        print("No extra check for this pair of substitutions.")
    ref = doc["reference"][w]
    h = v.table(ref["frame"], *(ref["sites"].index(u) for u in r["lead"]))
    print(
        f"Measured original DNA    {sum(h[:4])} of {sum(h)} molecules have both calls."
    )
    print("No measurements of edited DNA here. No protein identity is inferred.")
    print(
        f"\nInspect counts    python3 -S review.py letters {w}-{p} --pair {r['lead'][0]} {r['lead'][1]}"
    )
