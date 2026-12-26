"""Read archived or locally generated combinations with the standard library."""

import gzip
import json
from textwrap import fill

from .combination_summary import inventory, records
from . import store

FILE = "combinations.json.gz"
FORMAT = "footprint-atlas/combinations/1"
LABELS = dict(
    site=("accessible", "protected"),
    pair=(
        "both accessible",
        "accessible / protected",
        "protected / accessible",
        "both protected",
    ),
    triangle=("all equal", "last differs", "middle differs", "first differs"),
    short=("below threshold", "at threshold or above"),
    long=("below threshold", "at threshold or above"),
)
PRIORITY = ("passed", "repeated", "weakened", "no warning", "unresolved")


def label(r):
    return " or ".join(LABELS[r["family"]][i] for i in r["event"])


def pooled(r):
    return [
        [v + w for v, w in zip(a, b, strict=True)]
        for a, b in zip(*r["tables"][1:], strict=True)
    ]


def score(r):
    return (PRIORITY.index(r["status"]), -min(r.get("change", [0])))


def sample(c, family):
    return next(r for r in c["rules"] if r["family"] == family)


def detail(doc, c, family="pair"):
    r = sample(c, family)
    print(f"{c['key']}   |   {family}   |   {r['status']}")
    print(
        f"First {c['first']}    Second {c['second']}    Double {c.get('double', 'unavailable')}"
    )
    if "motif" in c:
        print(
            {
                True: "Both edits weaken the same predicted CTCF match.",
                False: "The two edits did not meet the shared CTCF score rule.",
                None: "The CTCF comparison is unavailable.",
            }[c["motif"]]
        )
    if not r["sites"]:
        print("No eligible choice. This comparison is unresolved.")
        return
    print(fill("Readout positions   " + " ".join(map(str, r["sites"])), width=76))
    if r["span"]:
        a, b, k = r["span"]
        print(f"Interval {a} to {b}    threshold {k} of {len(r['sites'])} protected")
    print(
        f"Eligible {r['eligible']:,}/{r['searched']:,}    tied {r['tied']:,}    first by position"
    )
    p, a, b = pooled(r)
    double = None
    if "double_tables" in r:
        double = [sum(x) for x in zip(*r["double_tables"], strict=True)]
    print("\nLater counts out of 128     Original   First  Second     Sum  Double")
    for i, name in enumerate(LABELS[family]):
        obs = double[i] if double is not None else "-"
        flag = "*" if i in r["event"] else " "
        print(
            f"{flag} {name:<24} {p[i]:>8} {a[i]:>7} {b[i]:>7} {a[i] + b[i] - p[i]:>7} {obs:>7}"
        )
    print("Sum adds both changes to the original. Negative counts are impossible.")
    if r["event"]:
        pred = -sum(r["change"][1:])
        print(
            fill(
                f"* {label(r)}. Adding the effects gives {pred / 128:.1%}."
                + (
                    f" The saved double gave {sum(double[i] for i in r['event'])}/128."
                    if double is not None
                    else ""
                ),
                width=75,
            )
        )
        print(
            "Shortfall in each batch   "
            + "   ".join(f"{n / 64:+.1%}" for n in r["change"])
        )
        print(
            f"Positive blocks {sum(x > 0 for x in r['blocks'])}/8    corrected bound {min(1, doc['tests'] * r['p']):.4g}    {doc['tests']:,} tests"
        )
        if "valid_pairs" in r:
            print(
                "All local pairs valid    "
                + "    ".join("yes" if all(p) else "no" for p in r["valid_pairs"])
            )
    else:
        print("No pilot shortfall. The example is the first eligible location.")
    if family == "pair":
        i, j = r["sites"]
        print(f"\nProtected at {j} within each group at {i}")
        print("Group                 Original     First    Second    Double")
        for k, group in ((0, "Accessible"), (2, "Protected")):
            cells = []
            for table in (p, a, b, double):
                if table is None:
                    cells.append("-")
                    continue
                n = table[k] + table[k + 1]
                cells.append(f"{table[k + 1]}/{n}" if n else "empty")
            print(f"{group:<20}" + "".join(f"{value:>10}" for value in cells))
    cover = r["coverage"]
    if cover:
        print(
            f"\nRecorded original     {cover['complete']}/{cover['n']} fully read    {cover['blank']} blank"
        )
        if "inside" in cover:
            print(
                f"Group membership      {cover['inside']} inside    {cover['outside']} outside    {cover['unknown']} unresolved"
            )
    else:
        print("\nNo original measurements supplied.")
    if "unavailable" in c:
        print("Double excluded    " + c["unavailable"])
    if family == "pair" and c.get("extra"):
        print(
            f"Separate follow-up    {2 * c['extra']['half']} further predictions per version in the export."
        )


def display(doc, combo=None, window=None, family="pair"):
    if family not in LABELS or (combo and window):
        raise ValueError("Choose a combination or one window and a known family")
    print(
        "TWO EDITS    "
        + {
            "archive": "saved mouse SMFNet predictions",
            "demo": "constructed example with repeated rows",
            "input": "supplied predictions",
        }[doc["source"]]
    )
    if combo:
        hit = next(
            (
                c
                for w, c in records(doc)
                if combo == c["key"]
                or ("double" in c and w + "-" + c["double"] == combo)
            ),
            None,
        )
        if hit is None:
            raise ValueError("Unknown combination ID")
        detail(doc, hit, family)
    else:
        windows = [w for w in doc["windows"] if not window or w["window"] == window]
        if not windows:
            raise ValueError("Unknown window")
        part = dict(doc, windows=windows)
        cases = [c for _, c in records(part)]
        saved = sum("check" in c for c in cases)
        print(
            f"Combinations {len(cases):,}    Regions {len(windows)}    Usable doubles {saved}"
        )
        print("Test                 Tried   Warnings   Repeated   Passed")
        for name, record in inventory(part).items():
            print(
                f"{name:<16}{record['available']:>10,}{record['warnings']:>11,}{record['repeated']:>11,}{record['passed']:>9,}"
            )
        print("Repeated means a shortfall of at least 5 points in all three batches.")
        print("Passing also requires the adjusted bound under independent rows.")
        chosen = sorted(cases, key=lambda c: (score(sample(c, family)), c["key"]))
        hits = [c for c in chosen if sample(c, family)["status"] == "passed"]
        listing = chosen[:12] if window else hits[:12]
        if listing:
            print(
                f"\n{window or 'Passing'}  |  {family}   |   showing {len(listing)} of {len(chosen) if window else len(hits)}"
            )
            for c in listing:
                r = sample(c, family)
                sites = (
                    " ".join(map(str, r["sites"]))
                    if not r["span"]
                    else f"{r['span'][0]} to {r['span'][1]}"
                )
                print(f"  {c['key']:<27}  {sites or '-':<17} {r['status']}")
    if doc["source"] == "demo":
        print("The synthetic repeats demonstrate the arithmetic only.")
    else:
        print("These are model checks. An impossible sum can reflect saturation.")


def show(directory, combo, window, family="pair"):
    store.verify(directory)
    with gzip.open(directory / FILE, "rt", encoding="utf-8") as stream:
        doc = json.load(stream)
    if doc.get("format") != FORMAT:
        raise ValueError("Unknown combination report")
    display(doc, combo, window, family)
