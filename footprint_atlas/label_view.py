"""Read a portable rule screen, including on a terminal without scientific packages."""

import base64
import gzip
import json
from textwrap import fill

from . import store
from .link_evidence import gap, tipping

FILE = "labels.json.gz"
FORMAT = "footprint-atlas/labels/1"
FAMILIES = ("site", "count", "pair", "full")


def payload(doc):
    """Keep complete masks and counts. The offline viewer omits internal checksums."""
    cases = []
    for c in doc["edits"]:
        mini = [{k: v for k, v in r.items() if k != "fingerprint"} for r in c["rules"]]
        cases.append(dict(c, rules=mini))
    encoded = store.encode(dict(doc, edits=cases)).encode("utf-8")
    return base64.b64encode(gzip.compress(encoded, mtime=0)).decode("ascii")


def outcome(case):
    base = {k: v for k, v in case.items() if k != "rules"}
    if not case["rules"]:
        return dict(**base, status="unresolved", passed=0, opposing=0)
    passed = [r for r in case["rules"] if r["passed"]]
    opposing = [
        f
        for f in FAMILIES
        if sum(r["joint_ok"] for r in case["rules"] if r["family"] == f) == 2
    ]
    return dict(
        **base,
        status="opposing" if opposing else "passed" if passed else "exploratory",
        passed=len(passed),
        opposing=len(opposing),
        directions="|".join(r["family"] + " " + r["direction"] for r in passed),
        joint="|".join(opposing),
    )


def percent(a, b):
    return f"{a}/{b} ({a / b:.1%})" if b else "unresolved"


def groups(cells):
    a, b, c, d = cells
    return f"{percent(b, a + b):>14}    {percent(d, c + d):>14}"


def link_text(pair, extra=""):
    x, y = pair["sites"]
    print(f"  {extra}Position {y} protected, grouped by position {x}")
    print("                   First open     First protected    Counts 00,01,10,11")
    for name, key in (("Original", "ref"), ("Edited", "alt")):
        counts = [u + v for u, v in zip(*pair[key][-2:], strict=True)]
        print(f"  {name:<11} {groups(counts)}     {','.join(map(str, counts))}")
    if "adjusted" in pair:
        tail = pair["adjusted"]
        print(f"  Dependence beyond single-site rates   adjusted p = {tail:.3g}")
    if pair.get("reserve"):
        print("  Additional predictions from the same model")
        link_text(dict(**pair["reserve"], sites=pair["sites"]))
    if "all_pairs" in pair:
        print(
            f"  Allowing either direction over {pair['family']:,} pairs   adjusted p = {pair['all_pairs']:.3g}"
        )
        return
    if pair.get("recorded") is None:
        print("  Measured original unavailable.")
        return
    x = gap(pair["recorded"])
    tip = tipping(pair["recorded"])
    print(f"  Measured original   {x.complete}/{x.total} have both calls.")
    if x.lower is not None:
        print(
            f"  Possible conditional difference   {100 * float(x.lower):+.1f} to {100 * float(x.upper):+.1f} points"
        )
        if not x.guaranteed:
            print("  A group could be empty.")
    if tip.required is not None:
        label = "opposite" if tip.sign > 0 else "matching"
        print(
            f"  Erasing the observed sign requires {label} calls on at least {tip.required}/{tip.incomplete} incomplete rows."
        )
    elif tip.sign:
        print("  No allowed filling changes the sign.")


def detail(z):
    print(f"{z['edit']}    {z['positions']} retained positions")
    if not z["rules"]:
        print("No shared eligible positions remain. This comparison is unresolved.")
        return
    print("Edited minus original, in percentage points. Early chooses the rule.")
    print(
        "Family  Pick      Early   Check 1  Check 2    Later across ties   Flag    Unknown  Definition"
    )
    for r in z["rules"]:
        sign = 1 if r["direction"] == "more" else -1
        a, b = sorted((100 * sign * r["low"], 100 * sign * r["high"]))
        c, d = [100 * (r[k + "_alt"] - r[k + "_ref"]) / 64 for k in ("first", "second")]
        total = sum(r["original_" + k] for k in ("yes", "no", "unknown"))
        gap = f"{r['original_unknown']}/{total}" if total else "n/a"
        print(
            f"{r['family']:<7} {r['direction']:<5} {sign * 100 * r['early']:+z8.1f} {c:+8.1f} {d:+8.1f}    {a:+z6.1f} to {b:+z6.1f}  {'yes' if r['passed'] else ' - ':>4} {gap:>10}  {r['label']}"
        )
    print(
        "Unknown counts original measured molecules whose missing calls could change the answer."
    )
    print(
        "More and less are training directions. Ties cover equally good rules on pooled later rows."
    )
    for r in z["rules"]:
        if r["family"] == "pair" and r["pair"]:
            print()
            link_text(r["pair"], r["direction"].capitalize() + " choice. ")


def explain_rule(doc, row, choice):
    print(
        {
            "demo": "Constructed example",
            "archive": "Saved mouse predictions",
            "input": "Supplied predictions",
        }[doc["source"]]
    )
    inv = next(x for x in doc["inventory"] if x["window"] == row["window"])
    print(row["edit"], "  Original measurements    Guard", doc["guard"], "bp")
    if choice == "sites":
        print("Offset   Use in comparison    Readable / total")
        for p in inv["positions"]:
            ratio = (
                f"{p['calls']}/{inv['recorded']}" if p["calls"] is not None else "n/a"
            )
            print(f"{p['site']:6}   {p['why']:<18}   {ratio}")
        print("Guard excludes positions close to any single edit in the region.")
        print("Eligibility and reading coverage cannot establish protein identity.")
        return
    if not row["rules"]:
        print("No common usable positions. The result is unresolved.")
        return
    sites = [p["site"] for p in inv["positions"] if p["why"] == "retained"]
    print(
        "Selected for",
        "an increase" if choice == "more" else "a decrease",
        "on the first predictions.",
    )
    for rule in row["rules"]:
        if rule["direction"] != choice:
            continue
        print(f"  {rule['family']:6}   {rule['label']}")
        if inv["recorded"]:
            print(
                f"    Original calls   {rule['original_yes']} yes   {rule['original_no']} no   {rule['original_unknown']} unresolved"
            )
        if rule["family"] == "full" and rule["masks"]:
            print("    All positions in at least one numbered group must be protected.")
            for i, word in enumerate(rule["masks"], 1):
                mask = int(word, 16)
                group = [
                    p for j, p in enumerate(sites) if mask >> (len(sites) - 1 - j) & 1
                ]
                print(
                    fill(
                        " ".join(map(str, group)) or "always",
                        width=78,
                        initial_indent=f"    {i:3}    ",
                        subsequent_indent=" " * 11,
                    )
                )
    print("Rules were chosen on predictions. Coverage refers to original DNA only.")


def display(doc, edit=None, window=None, explain=None):
    if edit and window:
        raise ValueError("Choose an edit or window")
    if doc["format"] != FORMAT:
        raise ValueError("Unknown rule format")
    rows = [
        x
        for x in doc["edits"]
        if (not edit or x["edit"] == edit) and (not window or x["window"] == window)
    ]
    if not rows:
        raise ValueError("No matching label screen")
    if explain:
        if len(rows) != 1:
            raise ValueError("Choose one edit for --explain")
        return explain_rule(doc, rows[0], explain)
    source = {
        "archive": "Saved mouse model",
        "demo": "Constructed example",
        "input": "Supplied predictions",
    }[doc["source"]]
    print(
        f"{source}   {len(rows)} shown   {doc['tests']} in the full screen   guard {doc['guard']} bp"
    )
    if len(rows) == 1:
        detail(rows[0])
    else:
        for family in FAMILIES:
            v = [r for z in rows for r in z["rules"] if r["family"] == family]
            hits = [
                sum(r["passed"] for r in v if r["direction"] == k)
                for k in ("more", "less")
            ]
            both = sum(
                sum(r["joint_ok"] for r in z["rules"] if r["family"] == family) == 2
                for z in rows
            )
            print(
                f"{family:6}    {hits[0]:4} more    {hits[1]:4} less    {both:4} opposing"
            )
        values = [outcome(c) for c in rows]
        active = [x for x in values if x["passed"] or x["opposing"]]
        print(
            "Unresolved",
            sum(x["status"] == "unresolved" for x in values),
            "   Flagged edits",
            len(active),
        )
        if window:
            for row in values:
                print(" ", row["edit"], row.get("directions") or row["status"])
        elif active:
            print("Examples  " + ", ".join(x["edit"] for x in active[:8]))
    print(
        "Checks evaluate the same model. They cannot establish protein identity or confirm a change in living cells."
    )


def show(directory, edit=None, window=None, explain=None):
    store.verify(directory)
    with gzip.open(directory / FILE, "rt", encoding="utf-8") as f:
        doc = json.load(f)
    display(doc, edit, window, explain)
