"""Plain text review of the fitted labels, original calls and the later checks."""

import base64
from collections import Counter
import csv
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path
import re
from statistics import mean

from association.terminal import inputs
from hidden.terminal import rows, extra_columns, histogram
from footprint_atlas import label_view as view, link_evidence as le

ROOT = Path(__file__).resolve().parent


@lru_cache(None)
def gallery():
    text = (ROOT / "explore.html").read_text(encoding="utf-8")
    raw = re.search(
        r'<script id="payload" type="application/octet-stream">([A-Za-z0-9+/=]+)</script>',
        text,
    )
    if raw is None:
        raise ValueError("Missing protection comparisons")
    return json.loads(gzip.decompress(base64.b64decode(raw[1], validate=True)))


def fetch(name):
    with (ROOT / "results" / (name + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def overview():
    print("PROTECTION    How much information helps after the first predictions?")
    print("742 simulated single-letter changes. Same rules on two later checks each.")
    print("                       Mean increase in points      Passed")
    print("                    Earlier choice    Later     More    Less")
    info = fetch("families")
    for family, label in zip(
        view.FAMILIES,
        ("One position", "Total threshold", "Up to two sites", "Any increasing"),
        strict=True,
    ):
        a, b = (
            next(r for r in info if r["family"] == family and r["direction"] == d)
            for d in ("more", "less")
        )
        print(
            f"{label:<18} {100 * float(a['discovery']):11.1f}   {100 * float(a['later']):6.1f}   {int(a['passed']):6}  {int(b['passed']):6}"
        )
    print("The first two columns concern rules selected for an increase.")
    print("An increasing rule can only stay on or turn on when more positions are protected.")
    print("All 17 single-site flags were among the 19 found by the two-site screen.")
    print(
        "No edit passed in both directions. Edited sequences have no matching measurements."
    )
    print()
    print(
        "Look at a worked example    python3 -S review.py order R01-G922C --pair 882 956"
    )
    print("Check every definition      python3 -S review.py order R01-G922C")
    print("Check the reporter study    python3 -S review.py order reporters")


def reporters():
    print(
        "MEASURED REPORTERS   Which mark pattern predicts the authors' TF annotations?"
    )
    print("Eight comparisons at the same number of motifs and treatment time.")
    print("Average absolute error in the background difference, in percentage points.")
    print("Mapping   Outer sites   Edges   Outer   Re-paired   Same molecule")
    all_scores = fetch("flank_scores")
    for m, v in product(("gapped", "relaxed"), ("nearest", "shared")):
        values = [
            r
            for r in all_scores
            if r["method"] == m
            and r["layout"] == v
            and r["metric"] == "difference"
            and float(r["penalty"]) == 0.1
        ]
        a, b, c, d = [
            100 * mean(float(y[k]) for y in values)
            for k in ("inner", "outer", "product", "full")
        ]
        print(f"{m:<10}{v:<12} {a:6.2f} {b:7.2f} {c:11.2f} {d:15.2f}")
    print(
        "Nearest chooses probes on either side in each background. Shared uses identical positions."
    )
    print(
        "Re-pairing preserves the inner and outer distributions but loses their same-read link."
    )
    print(
        "The score measures agreement with a caller that also uses local information."
    )
    print(
        "The mappings reuse the same reads. There is no independent per-molecule TF truth."
    )


def manual(case, pair):
    w, tag = case["edit"].split("-", 1)
    i, j = pair
    if i >= j or min(abs(x - case["change"]) for x in pair) <= 5:
        raise ValueError("Use two increasing positions outside the five-base guard")
    predictions, measured = inputs()
    if any(k not in predictions[w]["WT"] or k not in predictions[w][tag] for k in pair):
        raise ValueError("Choose two shared eligible positions in this window")

    def sample(t):
        return [
            histogram(predictions[w][t], i, j, start, start + 64)
            for start in range(0, 192, 64)
        ]

    cells = Counter(zip(measured[w][i], measured[w][j], strict=True))
    recorded = [cells[a, b] for a, b in product((1, 2, 0), repeat=2)]
    out = dict(sites=pair, ref=sample("WT"), alt=sample(tag), recorded=recorded)
    grid = list(predictions[w]["WT"])
    count = {
        r["version"]: r
        for r in rows("extra.csv.gz", ROOT.parent / "hidden")
        if r["window"] == w and r["version"] in ("WT", tag)
    }
    if tag in count:
        n = int(count[tag]["n"])

        def extra(t):
            a = extra_columns(count[t], grid)
            return [histogram(a, i, j, b, b + n // 2) for b in (0, n // 2)]

        u, v = extra("WT"), extra(tag)
        size = sum(int(r["pairs"]) for r in fetch("all_pairs"))
        tail = le.crossed(u, v).tail()
        out["reserve"] = dict(
            ref=u, alt=v, family=size, all_pairs=float(min(1, 2 * size * tail))
        )
    return out


def sensitivity(p, cap):
    cells = p["recorded"]
    a, b, u, c, d, v, e, f, w = cells
    info = le.gap(cells)
    print(f"  Complete original    {view.groups([a, b, c, d])}")
    if info.observed is None or info.observed == 0:
        print("  Complete measurements have no defined nonzero sign to challenge.")
        return
    hits = b + c if info.observed > 0 else a + d
    event = "opposite" if info.observed > 0 else "matching"
    n = u + v + e + f + w
    print(f"  Complete molecules with {event} calls   {hits}/{info.complete}")
    if cap is not None:
        worst = le.opposed(cells, cap)
        print(
            f"  If at most {min(n, cap)} of {n} incomplete molecules have {event} calls,"
        )
        print(f"  the most adverse possible gap is {float(worst) * 100:+.2f} points.")


def show(key=None, pair=None, cap=None, explain=None):
    if explain:
        return view.display(gallery(), edit=key, explain=explain)
    if (pair or cap is not None) and (not key or key == "reporters"):
        raise ValueError("Choose one full edit ID")
    if cap is not None and cap < 0:
        raise ValueError("Use a nonnegative limit")
    if key is None:
        return overview()
    if key == "reporters":
        return reporters()
    doc = gallery()
    if key in {x["window"] for x in doc["inventory"]}:
        if pair or cap is not None:
            raise ValueError("Choose a single edit for this comparison")
        return view.display(doc, window=key)
    case = next((x for x in doc["edits"] if x["edit"] == key), None)
    if not case:
        raise ValueError("Choose an edit or a region from the saved panel")
    if pair:
        p = manual(case, pair)
        print(f"{key}    Simulated mouse edit. Manually specified positions.")
        print("  Original and edited draw counts on two later prediction batches")
        view.link_text(p)
        sensitivity(p, cap)
        print(
            "Only original DNA has measured calls. No protein identity or timing follows."
        )
    else:
        view.display(doc, edit=key)
        if cap is not None:
            links = [r["pair"] for r in case["rules"] if r["pair"]]
            if not links:
                raise ValueError("No two-position rule here. Choose --pair explicitly.")
            for p in links:
                print("Pair", *p["sites"])
                sensitivity(p, cap)
