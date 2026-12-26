"""Offline terminal review of three-site networks, with a pair-preserving slider."""

from collections import Counter
import gzip
import json
from . import store
from .triple_groups import orient

FILE = "triples.json.gz"
FORMAT = "footprint-atlas/triples/1"


def together(values):
    """Combine the two evaluation batches only."""
    a, b = values[1:]
    return [u + v for u, v in zip(a, b, strict=True)]


def shifted(values, n111):
    if len(values) != 8 or min(values) < 0 or not isinstance(n111, int):
        raise ValueError("Expected eight counts and an integer choice")
    k = n111 - values[7]
    a = [v + k if i.bit_count() % 2 else v - k for i, v in enumerate(values)]
    if min(a) < 0:
        raise ValueError(
            "The chosen count is impossible with the three local pair tables"
        )
    return a


def status(r, tests):
    e = r["example"]
    if not e:
        return "no selection"
    if r["band"] == "manual":
        return "manual"
    if not e["direction"]:
        return "pilot tie"
    if r["band"] == "spaced" and e["bound"] <= 0.05 / tests:
        return "row test passed"
    return "signs repeated" if e["repeat"] else "did not repeat"


def resolution(r, tests):
    """Which patterns could have passed? Keep this separate from the outcome."""
    e = r["example"]
    if not e:
        return "no selection"
    if not e["direction"]:
        return "pilot tie"
    if min(e["support"]) == 1:
        return "fixed in at least one check"
    if r["band"] != "spaced":
        return "descriptive"
    if e["minimum"] > 0.05 / tests:
        return "cutoff unreachable"
    return "cutoff attainable"


def count(y, n):
    return f"{y}/{n} ({y / n:.1%})" if n else "unresolved"


def range_text(low, high):
    return f"{low:.1%} to {high:.1%}" if low is not None else "unresolved"


def details(r, tests, joint=None, response="middle"):
    e = r["example"]
    print(
        f"\n{r['edit']}   {r['band']}   {r['triples']:,} triples   {status(r, tests)}"
    )
    if not e:
        if joint is not None:
            raise ValueError("No three positions to rearrange in this category")
        print(
            "No triples at this spacing."
            if not r["triples"]
            else "All pilot scores tied at zero."
        )
        return
    e = orient(e, response)
    a, b, c = e["sites"]
    print(f"Group by {a} and {c}. Within each group, how often is {b} protected?")
    print("1 = protected. 0 = accessible. 128 later draws per sequence.")
    print("\nGroup      Original DNA       Edited DNA       Allowed by edited pairs")
    for j, (x, y) in enumerate(zip(e["groups_before"], e["groups_after"], strict=True)):
        n = y["n"]
        bounds = range_text(y["low"] / n, y["high"] / n) if n else "unresolved"
        print(
            f" {j:02b}  {count(x['marked'], x['n']):>17} {count(y['marked'], n):>17}   {bounds:>18}"
        )
    if joint is not None:
        alt = shifted(together(e["edited"]), joint)
        print(
            f"\nAlternative with {joint} protected at all three, keeping the local pairs."
        )
        for i, k in enumerate((0, 1, 4, 5)):
            print(f" {i:02b}  " + count(alt[k + 2], alt[k] + alt[k + 2]))
    print("Only these three pairs are fixed. The ranges are linked across groups.")
    print("\nThree-site score     pilot       next        last")
    print("                 " + "".join(f"{v:>11.3f}" for v in e["rank"]))
    print("Positive favors the arrangement with a triply protected draw.")
    if e["bound"] is not None:
        print(f"Crossed checks    p = {e['tails'][0]:.4g} and {e['tails'][1]:.4g}")
        print(
            f"Possible counts at fixed pairs and pooled total    {e['support'][0]} and {e['support'][1]}"
        )
        if min(e["support"]) == 1:
            print("At least one check has a single possible answer.")
        if r["band"] == "spaced":
            print(
                f"Both must pass {0.05 / tests:.3g}. Best attainable larger p  {e['minimum']:.3g}"
            )
            if min(e["support"]) > 1:
                print("Resolution   " + resolution(r, tests))
        else:
            print("Descriptive checks only for this group of sites.")
        print("Tests assume independent draws. The two checks reuse batches.")
    obs = e["observed"]
    if obs is not None:
        print(
            f"\nOriginal measurements    {obs['complete']} / {obs['n']} with all three calls"
        )
        print("Group    Recorded response    Possible with missing calls")
        for i, g in enumerate(obs["groups"]):
            print(
                f" {i:02b}    {count(g['marked'], g['n']):>16}    "
                + range_text(g["low"], g["high"])
            )
    else:
        print("No measured original rows supplied.")


def display(doc, edit=None, window=None, joint=None, response="middle"):
    if edit and window:
        raise ValueError("Choose one edit or one window")
    if joint is not None and not edit:
        raise ValueError("--joint requires a single edit")
    if doc.get("format") != FORMAT:
        raise ValueError("Unknown triple report format")
    tests = doc["tests"]
    source = {
        "archive": "SMFNET PREDICTIONS",
        "demo": "CONSTRUCTED EXAMPLE",
        "input": "SUPPLIED PREDICTIONS",
    }[doc["source"]]
    print(source + "    THREE-SITE COMPARISON")
    rows = [
        r
        for r in doc["panels"]
        if (edit is None or r["edit"] == edit)
        and (window is None or r["window"] == window)
    ]
    if not rows:
        raise ValueError("No matching edit or window in this report")
    if doc["manual"]:
        print("Sites specified by hand. Descriptive checks only.")
    else:
        print("First 64 draws choose sites. Later batches of 64 check the score.")
        print(f"Spaced triples require gaps of at least {doc['separation']} bases.")
    if edit or len({r["edit"] for r in rows}) == 1:
        if joint is not None and not any(
            r["band"] in ("spaced", "manual") and r["example"] for r in rows
        ):
            raise ValueError("No primary or manually chosen sites to rearrange")
        for r in rows:
            details(r, tests, joint if r["band"] != "nearby" else None, response)
    else:
        for band in ("spaced", "nearby"):
            part = [r for r in rows if r["band"] == band]
            counts = Counter(status(r, tests) for r in part)
            print(
                f"\n{band}   {len(part)} edits    {sum(r['triples'] for r in part):,} triples"
            )
            for name, n in sorted(counts.items()):
                print(f" {n:5}    {name}")
            if band == "spaced":
                print("  What the later samples could resolve")
                for name, n in sorted(
                    Counter(resolution(r, tests) for r in part).items()
                ):
                    print(f" {n:5}    {name}")
        if window:
            print("\nEdit                 Spaced sites         Later checks")
            for r in rows:
                if r["band"] != "spaced":
                    continue
                e = r["example"]
                xyz = " / ".join(map(str, e["sites"])) if e else "unresolved"
                print(f"{r['edit']:<20} {xyz:<22} {status(r, tests)}")
    if doc["source"] == "demo":
        print("\nArtificial counts illustrate the calculation only.")
    else:
        print(
            "\nEdited calls are model predictions. Signs alone cannot establish binding or an edit effect in cells."
        )


def show(path, edit=None, window=None, joint=None, response="middle"):
    store.verify(path)
    with gzip.open(path / FILE, "rt", encoding="utf-8") as f:
        data = json.load(f)
        display(data, edit, window, joint, response or data.get("response", "middle"))
