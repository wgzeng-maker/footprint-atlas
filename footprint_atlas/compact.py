"""Portable readout network queries. No scientific packages needed to inspect a saved map."""

import gzip
import json
from collections import Counter
from textwrap import fill

from . import store, letters, compact_evidence

FORMAT = "footprint-atlas/compact/1"
LABELS = {
    "changed": "Different measurement grids",
    "few_sites": "Fewer than two shared positions",
    "few_rows": "Insufficient prediction rows",
    "flag": "At least one pair reached the cutoff twice",
    "unknown": "Unresolved because predictions are incomplete",
    "below": "No pair reached the cutoff twice",
    "deferred": "Outside the funded set",
    "unresolved": "Pilot unresolved",
    "missing": "Incomplete follow-up",
}


def load(path):
    store.verify(path)
    with gzip.open(path / "compact.json.gz", "rt", encoding="utf-8") as f:
        doc = json.load(f)
    if doc.get("format") != FORMAT:
        raise ValueError("Not a compact map")
    return doc


def totals(w):
    rows = w["edits"]
    return dict(
        window=w["name"],
        edits=len(rows),
        scanned=sum(bool(r.get("blocks")) for r in rows),
        flagged=sum(bool(r["links"]) for r in rows),
        pairs=sum(r["pairs"] for r in rows),
        unresolved_pairs=sum(r["uncertain"] for r in rows),
        links=sum(len(r["links"]) for r in rows),
        readouts=len({(i, j) for r in rows for i, j, *_ in r["links"]}),
        targets=w["targets"],
        shown=len(w["selected"]),
        minimum_proven=int(w["exact"]),
        more_readable=sum(len(r.get("readable", ())) for r in rows),
        required=len(w["required"]) if w["exact"] else "",
        extra_options=len(w["optional"]) if w["exact"] else "",
        skipped=w["skipped"],
    )


def status(w, pair):
    xy = list(pair)
    if not w["exact"]:
        return "shown" if xy in w["selected"] else "other"
    if xy in w["required"]:
        return "required"
    if xy in w["selected"]:
        return "chosen"
    if xy in w["optional"]:
        return "alternative"
    return "other"


def later(link, points):
    """Did the same pair retain the signed change on the pooled extra draws?"""
    if len(link) < 4:
        return None
    extra = link[3]
    return 100 * link[2] * sum(extra[8:]) >= points * sum(extra[:4])


def outside(w, row, points):
    """One link per direction seen only outside the display at additional depth."""
    passing = [z for z in row["links"] if later(z, points)]
    seen = {z[2] for z in passing if z[:2] in w["selected"]}
    for link in passing:
        if link[2] not in seen:
            seen.add(link[2])
            yield link


def read(w, r, pair):
    if not r.get("blocks"):
        raise ValueError(LABELS[r["status"]])
    ij = letters.locate(w, pair)
    kl = letters.locate(r, pair)
    stages = [
        (letters.table(wt, *ij), letters.table(ed, *kl))
        for wt, ed in zip(w["blocks"], r["blocks"], strict=True)
    ]
    original = letters.table(w["observed"], *ij) if w["observed"] else None
    return stages, original


def extra_counts(w, r, pair):
    """Match each additional half to an equal number of original predictions."""
    if not r.get("extra"):
        return None
    n = r["extra"][0]["n"]
    ij, kl = letters.locate(w, pair), letters.locate(r, pair)
    return [
        (letters.table(wt, *ij), letters.table(alt, *kl))
        for wt, alt in zip(w["extra"][str(n)], r["extra"], strict=True)
    ]


def comparison(w, r, points):
    """Test every nominated pair, regardless of the initial threshold."""
    if not r.get("blocks"):
        return
    extra = r.get("extra")
    size = (extra or r["blocks"])[0]["n"]
    for key, method in (("selected", "display"), ("by_sites", "totals")):
        for rank, pair in enumerate(w[key], 1):
            row = dict(
                window=w["name"],
                edit=r["edit"],
                method=method,
                rank=rank,
                left=pair[0],
                right=pair[1],
                source="extra" if extra else "search",
                size=size,
            )
            if not all(i in r["sites"] for i in pair):
                yield dict(**row, outcome="excluded")
                continue
            stages = extra_counts(w, r, pair) or read(w, r, pair)[0]
            for k, (lo, hi) in enumerate(signed_bounds(stages), 1):
                row[f"low{k}"] = int(lo * size)
                row[f"high{k}"] = int(hi * size)
            yield dict(**row, outcome=classify(stages, points))


def show_comparison(doc, w, r):
    if not r.get("blocks") or not w["selected"]:
        print(
            "No comparison available. The edit was skipped or this region has no flags."
        )
        return
    if r.get("extra"):
        print(f"Extra predictions    {r['extra'][0]['n']} per half per version")
    else:
        print("Using the two batches that chose the lists. No additional check.")
    print("Change in agreement, edited minus original, in percentage points.")
    print("Agreement means both accessible or both protected on the same molecule.")
    rows = list(comparison(w, r, doc["points"]))
    for key, header in (
        ("display", "Compact map"),
        ("totals", "Ranked by single-site percentages"),
    ):
        print(f"\n{header}")
        print("Pair               Batch 1         Batch 2     Both at cutoff")
        for q in rows:
            if q["method"] != key:
                continue
            pair = f"{q['left']} / {q['right']}"
            if q["outcome"] == "excluded":
                print(f"{pair:<16} excluded for this edit")
                continue

            def value(k):
                a, b = [q[v + k] for v in ("low", "high")]

                def fmt(x):
                    return f"{100 * x / q['size']:+.2f}"

                return fmt(a) if a == b else fmt(a) + " to " + fmt(b)

            print(f"{pair:<13} {value('1'):>12}    {value('2'):>12}     {q['outcome']}")
    if len(w["by_sites"]) < len(w["selected"]):
        print("Fewer pairs qualify for the site ranking. It needs complete predictions")
        print("and, when measurements are supplied, 20 jointly readable originals.")
    print(
        "\nThe ranking assumes independent sites. Both tables use actual predicted pairs."
    )
    print("The lists are fixed per region. Use --pair LEFT RIGHT to see the counts.")


def signed_bounds(stages):
    return [letters.difference(a, b) for a, b in stages]


def reference(w, pair):
    if not w["observed"]:
        return {}
    i, j = letters.locate(w, pair)
    h = letters.table(w["observed"], i, j)
    n = sum(h)
    both = sum(h[:4])
    span = w["spans"][i][j - i - 1]
    if not both <= span <= n:
        raise ValueError("Invalid original support")
    out = dict(
        original_total=n,
        original_both=both,
        original_agree=h[0] + h[3],
        original_span=span,
    )
    if w.get("prefix"):
        z = letters.table(w["prefix"], i, j)
        if sum(z[4:]):
            raise ValueError("Incomplete original prefix")
        out.update(prefix_size=sum(z), prefix_agree=z[0] + z[3])
    return out


def show_reference(w, pair):
    info = reference(w, pair)
    if not info:
        print("No original measurements available.")
        return
    n, known, h = info["original_total"], info["original_both"], info["original_agree"]
    print(f"\nMeasured original DNA    {known}/{n} with both calls.")
    print(
        f"  Agreement when readable    {h}/{known} ({h / known:.1%})"
        if known
        else "  No jointly readable molecules."
    )
    for label, m in (("All originals", n), ("Spanning pair", info["original_span"])):
        if m:
            print(
                f"  {label:<18} {m:>6} rows    {h / m:.1%} to {(m - known + h) / m:.1%} possible"
            )
        else:
            print(f"  {label:<18} no rows")
    if "prefix_size" in info:
        a, b = info["prefix_agree"], info["prefix_size"]
        print(f"  First {b} original predictions    {a}/{b} ({a / b:.1%}) agree")
    print(
        "Span requires a call at or beyond each end. Ranges fill gaps in these samples."
    )


def classify(stages, points):
    bounds = signed_bounds(stages)
    if all(100 * lo >= points for lo, hi in bounds):
        return "increase"
    if all(100 * hi <= -points for lo, hi in bounds):
        return "decrease"
    if all(100 * hi >= points for lo, hi in bounds) or all(
        100 * lo <= -points for lo, hi in bounds
    ):
        return "unresolved"
    return "below"


def inside(h):
    n = h[2] + h[3]
    return f"{h[3]}/{n} ({100 * h[3] / n:.1f}%)" if n else "empty"


def shortcuts(doc, w, r):
    for i, j, sign, _ in outside(w, r, doc["points"]):
        print(
            f"Extra draws support {'an increase' if sign > 0 else 'a decrease'} only outside the short list."
        )
        print(f"Inspect one such pair with --pair {i} {j}")
    for i, j, sign, n, best in r.get("readable", ()):
        print(
            f"More readable {'increase' if sign > 0 else 'decrease'}    --pair {i} {j}"
        )
        print(
            f"Both calls on {n}/{w['measured']} originals. Best shown pair has {best}/{w['measured']}."
        )


def show_pair(doc, w, r, pair):
    stages, _ = read(w, r, pair)
    label = classify(stages, doc["points"])
    link = next((z for z in r["links"] if z[:2] == list(pair)), None)
    kind = status(w, pair) if link else "manual inspection"
    print(f"Positions {pair[0]} and {pair[1]}    {label}    {kind}")
    print("Agreement change, edited minus original")
    for name, change in zip(
        ("First check", "Second check"), signed_bounds(stages), strict=True
    ):
        print(f"  {name:<14} {letters.delta_text(change)}")
    halves = extra_counts(w, r, pair)
    if halves:
        a, b = (
            tuple(x + y for x, y in zip(*tables, strict=True))
            for tables in zip(*halves, strict=True)
        )
        stages.append((a, b))
        print("  Extra draws   ", letters.delta_text(letters.difference(a, b)))
        print(
            "  Half changes ",
            *(f"{d[0] + d[3] - c[0] - c[3]:+}/{sum(c)}" for c, d in halves),
        )
    elif doc["archive"]:
        print("  No additional check in this map at this pair.")
    print("\n0 accessible    1 protected    ? at least one missing")
    print(
        "Batch     DNA            00     01     10     11      ?    Right given left*"
    )
    for name, tables in zip(("First", "Second", "Extra"), stages):
        for tag, h in zip(("Original", "Edited"), tables, strict=True):
            print(
                f"{name:<9} {tag:<11} "
                + " ".join(f"{n:>6}" for n in (*h[:4], sum(h[4:])))
                + "    "
                + inside(h)
            )
    print("* Right protected among left-protected draws with both calls.")
    print("\nWhat if we kept only the individual site totals?")
    print("Batch     Possible agreement change         Independent estimate")
    labels = []
    for name, (a, b) in zip(("First", "Second", "Extra"), stages):
        band, label, product = compact_evidence.assess(
            a, b, link[2] if link else None, doc["points"]
        )
        guess = (
            f"{float(product) * 100:+.2f} points"
            if product is not None
            else "incomplete calls"
        )
        print(f"{name:<9} {letters.delta_text(band):<33} {guess}")
        labels.append(label)
    print("Ranges allow any pairing of the site totals. Independence is an assumption.")
    if link:
        joint = compact_evidence.sufficient(
            [compact_evidence.ranges(a, b) for a, b in stages[:2]],
            link[2],
            doc["points"],
        )
        print("Both checks    " + compact_evidence.DESCRIPTIONS[joint])
        if len(stages) == 3:
            print("Extra draws    " + compact_evidence.DESCRIPTIONS[labels[-1]])
    show_reference(w, pair)
    print("This map uses predicted edits. Two batches were searched together.")


def show_matrix(w):
    z = totals(w)
    shown = w["selected"]
    print(
        f"{w['name']}    {z['scanned']}/{z['edits']} edits scanned    {z['pairs']:,} pairs checked"
    )
    print(
        f"{z['flagged']} flagged edits    {z['targets']} edit directions    {z['links']:,} links"
    )
    if z["scanned"] != z["edits"] or z["unresolved_pairs"]:
        print(
            f"{z['edits'] - z['scanned']} unscored edits    {z['unresolved_pairs']} unresolved comparisons"
        )
    if not shown:
        print("No joint display is available for this window.")
        return
    print(
        f"{len(shown)} of {z['readouts']:,} distinct pairs shown. "
        + ("Minimum verified." if w["exact"] else "Coverage only. Minimum unverified.")
    )
    print("+ agreement rose    - agreement fell    . below cutoff")
    print("? unresolved        x excluded")
    rows = [r for r in w["edits"] if r["links"]]
    width = max(8, max(len(r["version"]) for r in rows))
    for k in range(0, len(shown), 12):
        cols = shown[k : k + 12]
        print()
        for q, xy in enumerate(cols, k + 1):
            line = f"{q:>3}    {xy[0]} / {xy[1]}    {status(w, xy)}"
            if w["observed"]:
                h = letters.table(w["observed"], *letters.locate(w, xy))
                line += f"    {sum(h[:4])}/{sum(h)} original reads"
            print(line)
        print(
            f"\n{'Edit':<{width}} "
            + " ".join(f"{j:>3}" for j in range(k + 1, k + 1 + len(cols)))
            + "    All links"
        )
        for r in rows:
            s = {(a, b): "+" if sign > 0 else "-" for a, b, sign, *_ in r["links"]}

            def symbol(e):
                if not all(k in r["sites"] for k in e):
                    return "x"
                if e in r.get("ambiguous", ()):
                    return "?"
                return s.get(tuple(e), ".")

            print(
                f"{r['version']:<{width}} "
                + " ".join(f"{symbol(e):>3}" for e in cols)
                + f"    {len(s):>5}"
            )
    print("\nAt least one example per flagged edit and direction is visible.")
    if w["exact"]:
        print("Required = used in every smallest display. Other choices can tie.")
    if z["more_readable"]:
        print(
            f"{z['more_readable']} directions have better original coverage elsewhere. Inspect an edit for details."
        )


def validate_options(edit, pair, compare, choose, trio):
    if sum(map(bool, (pair, compare, choose, trio))) > 1:
        raise ValueError("Choose only one of --compare, --pair, --sides or --trio")
    if (compare or choose or trio) and not edit:
        raise ValueError("Specify an edit for this comparison")


def show(
    doc, window=None, edit=None, pair=None, compare=False, choose=False, trio=None
):
    validate_options(edit, pair, compare, choose, trio)
    windows = doc["windows"]
    print(
        f"Model predictions    {doc['points']} points per check    {doc['size']} draws per version per check"
    )
    if doc["funded"]:
        print("Follow-up restricted to funded edits.")
    if pair is not None and not edit:
        raise ValueError("Select an edit for a pair inspection")
    if window is not None:
        windows = [w for w in windows if w["name"] == window]
        if not windows:
            raise ValueError("Unknown window")
    if edit:
        matches = [(w, r) for w in windows for r in w["edits"] if r["edit"] == edit]
        if len(matches) != 1:
            raise ValueError("Unknown single edit")
        w, r = matches[0]
        print(f"{edit}    {len(r['sites'])} retained positions    {r['pairs']:,} pairs")
        print(
            f"{LABELS[r['status']]}.    {len(r['links']):,} links    {r['uncertain']:,} unresolved pairs"
        )
        if choose or trio:
            from . import sides

            sides.show(doc, w, r, trio)
        elif compare:
            show_comparison(doc, w, r)
        elif pair is not None:
            show_pair(doc, w, r, pair)
        elif r.get("blocks"):
            if r["links"]:
                print("Pair             Change in agreement rates    Status")
                for i, j, s, *m in r["links"]:
                    if [i, j] not in w["selected"]:
                        continue
                    stages, _ = read(w, r, (i, j))
                    print(
                        f"{i:>5} / {j:<5}   "
                        + "   ".join(
                            letters.delta_text(b) for b in signed_bounds(stages)
                        )
                        + "   "
                        + status(w, (i, j))
                    )
                if any(link[:2] not in w["selected"] for link in r["links"]):
                    print("Other passing pairs remain available in the offline map.")
                shortcuts(doc, w, r)
            print("Choose any two retained positions with --pair LEFT RIGHT.")
            print(
                fill(
                    " ".join(map(str, r["sites"])),
                    width=84,
                    initial_indent="Positions   ",
                    subsequent_indent=" " * 12,
                )
            )
        return
    if window:
        show_matrix(windows[0])
        return
    z = Counter()
    for w in windows:
        z.update({k: i for k, i in totals(w).items() if isinstance(i, int)})
    print(
        f"{len(windows)} regions    {z['scanned']}/{z['edits']} single edits scanned    {z['pairs']:,} pairs tested"
    )
    print(f"{z['flagged']} edits with flags    {z['targets']} edit directions")
    side_rows = [r["sides"] for w in windows for r in w["edits"] if "sides" in r]
    if side_rows:
        print(
            f"{sum(q['tested'] for q in side_rows):,} trios checked    {sum(q['skipped'] for q in side_rows):,} unresolved"
        )
        print(
            f"{sum('pairs' in q for q in side_rows)} edits with opposite leads at a middle position"
        )
    print(
        f"{z['shown']} of {z['readouts']:,} distinct regional pairs display every direction."
    )
    print(
        f"{z['links']:,} links available in full    {z['unresolved_pairs']:,} unresolved comparisons"
    )
    if any(not w["exact"] for w in windows):
        print("Some windows have a complete display without a proven minimum.")
    if z["more_readable"]:
        print(
            f"{z['more_readable']} directions have a pair with better original coverage outside the display."
        )
    print(
        "A compact display summarizes an existing scan. Always scan new edits in full."
    )
    print("Agreement means both accessible or both protected on a single prediction.")
