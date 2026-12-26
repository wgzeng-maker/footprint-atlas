"""Cross-edit networks of selected pairs and their subsequent checks.

This module only reads counts. The full scan and the smaller checked example
share this renderer, including the terminal and GraphML representations.
"""

from collections import Counter
from fractions import Fraction as F
import xml.etree.ElementTree as ET

from . import thresholds, store, web, pair_evidence

MODES = ("within", "exception")
NAMES = ("pilot", "second", "third")
GRADE = {
    "both": "Both versions needed twice",
    "linked": "Paired calls needed twice",
    "repeated": "Size repeated",
    "direction": "Direction changed",
    "smaller": "Below the cutoff",
    "few": "Small group",
    "none": "No qualifying pair",
    "unsupported": "Unresolved input",
    "lost": "Not repeated",
    "passed": "Same sign twice",
    "crossed": "Also survives crossed batches",
}
MATCHED = {"linked", "both"}
EXCEPTIONS = {"passed", "crossed"}


def changes(tables):
    x, y = tables
    if any(len(h) != 4 or min(h) < 0 or sum(h) != 64 for h in (x, y)):
        raise ValueError("Expected two complete count tables with 64 draws each")

    def fraction(t):
        return F(t[3], t[2] + t[3]) if t[2] + t[3] else None

    a, b, c, d = [v - u for u, v in zip(x, y, strict=True)]
    return dict(
        left=(c + d) / 64,
        right=(b + d) / 64,
        agreement=(a + d) / 64,
        within=None
        if (min(x[2] + x[3], y[2] + y[3]) == 0)
        else float(fraction(y) - fraction(x)),
        exception=float(thresholds.bounds(x, y).forced),
    )


def metric(pair):
    return [changes(t) for t in pair["blocks"]]


def repeated(values):
    return bool(values[0] and all(v * values[0] > 0 for v in values[1:]))


def describe(pair):
    a, b, c = pair["blocks"]
    v = [changes(h) for h in (a, b, c)]
    cross = [changes([b[0], c[1]]), changes([c[0], b[1]])]
    flags = [x["exception"] for x in v]
    both = flags[1] * flags[2] > 0
    swap = [x["exception"] for x in cross]
    return dict(
        exception_twice=both,
        same_sign=repeated(flags),
        crossed=repeated([flags[0], *swap]),
        cross_bc=swap[0],
        cross_cb=swap[1],
    )


def cond_grade(r):
    if r["outcome"] == "linked" and r["second_keep"] == r["third_keep"] == "both":
        return "both"
    return r["outcome"]


def entry(record):
    pairs = record["pairs"]
    row = dict(
        edit=record["edit"],
        window=record["window"],
        changes=list(record["changes"]),
        grid=record["grid"],
        status=pairs["status"],
        pairs=pairs["pairs"],
    )
    if "shifts" not in pairs:
        if pairs["pairs"]:
            raise ValueError(
                "Rebuild the prediction report to see the paired movement map"
            )
        row.update({kind: dict(grade="unsupported", candidates=0) for kind in MODES})
        return row
    w = pairs["shifts"]
    choice = next(z for z in pairs["repeat"] if z["metric"] == "within")
    for k in MODES:
        p = w[k]
        h = row[k] = dict(
            grade="none",
            candidates=int(
                w["candidates"] if k == "exception" else choice["candidates"]
            ),
        )
        if not p:
            continue
        h.update(p, **describe(p))
        if k == "within":
            h["grade"] = cond_grade(choice)
            h["keep"] = [choice[n + "_keep"] for n in NAMES]
        else:
            h["grade"] = (
                "lost"
                if not h["same_sign"]
                else "crossed"
                if h["crossed"]
                else "passed"
            )
    return row


def document(report):
    rows = [entry(r) for r in report["records"] if r["source"] == "predicted"]
    if not rows:
        raise ValueError("This view requires a prediction run")
    s = report["settings"]
    return dict(
        format="footprint-atlas/changes/1",
        points=s["pair_points"],
        guard=s["guard"],
        rows=rows,
    )


def keep(r, mode):
    return r[mode]["grade"] in (MATCHED if mode == "within" else EXCEPTIONS)


def groups(rows, mode):
    return {
        (r["window"], r[mode]["left"], r[mode]["right"])
        for r in rows
        if "left" in r[mode]
    }


def coverage(h):
    n = sum(h) if h else 0
    if not n:
        return dict(observed=None, readable=None, members=None, low=None, high=None)
    z = pair_evidence.ranges(h)[1][1]
    return dict(
        observed=n,
        readable=sum(h[:4]),
        members=h[2] + h[3],
        low=float(z[0]) if z else None,
        high=float(z[1]) if z else None,
    )


def records(doc):
    for r in doc["rows"]:
        for k in MODES:
            h = r[k]
            v = dict(
                window=r["window"],
                edit=r["edit"],
                changes="|".join(map(str, r["changes"])),
                grid=r["grid"],
                status=r["status"],
                pairs=r["pairs"],
                metric=k,
                points=doc["points"] if k == "within" else None,
                candidates=h["candidates"],
                grade=h["grade"],
            )
            for name in (
                "left",
                "right",
                "exception_twice",
                "same_sign",
                "crossed",
                "cross_bc",
                "cross_cb",
            ):
                v[name] = h.get(name)
            v.update(coverage(h.get("original")))

            def join(a):
                return "|".join(map(str, a)) if a else ""

            v["original"] = join(h.get("original"))
            for t, n in enumerate(NAMES):
                x, y = h["blocks"][t] if "blocks" in h else (None, None)
                diff = changes((x, y)) if x else {}
                v[n + "_wt"] = join(x)
                v[n + "_alt"] = join(y)
                for stat in ("left", "right", "agreement", "within", "exception"):
                    v[n + "_" + stat] = diff.get(stat)
                v[n + "_keep"] = h.get("keep", [None] * 3)[t]
            yield v


def graph(doc):
    """A shared pair node represents a physical readout in one window."""
    root = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    for key, dtype in (
        ("kind", "string"),
        ("label", "string"),
        ("window", "string"),
        ("pairs", "int"),
        ("position", "string"),
        ("readable", "int"),
        ("observed", "int"),
        ("grade", "string"),
        ("metric", "string"),
        ("pilot", "double"),
        ("second", "double"),
        ("third", "double"),
        ("crossed", "boolean"),
    ):
        ET.SubElement(
            root, "key", id=key, **{"for": "all", "attr.name": key, "attr.type": dtype}
        )
    g = ET.SubElement(root, "graph", edgedefault="undirected", id="choices")
    ET.SubElement(g, "desc").text = (
        "Model predictions only. An edge records a pilot choice, including failures. "
        "Fractions use alternative minus original. The within cutoff is "
        + str(doc["points"])
        + " points. "
        "An exception above zero means 00 and 11 both increased and both mixed patterns decreased. "
        "A negative exception means the reverse. No order in time."
    )

    def add(element, **values):
        for name, v in values.items():
            if v is not None:
                ET.SubElement(element, "data", key=name).text = (
                    str(v).lower() if isinstance(v, bool) else str(v)
                )

    nodes = {}
    for t, r in enumerate(doc["rows"]):
        add(
            ET.SubElement(g, "node", id="e" + str(t)),
            kind="edit",
            label=r["edit"],
            window=r["window"],
            position="|".join(map(str, r["changes"])),
            pairs=r["pairs"],
        )
        for mode in MODES:
            h = r[mode]
            if "left" not in h:
                continue
            key = (r["window"], h["left"], h["right"])
            if key in nodes:
                continue
            label = f"{key[1]} / {key[2]}"
            nodes[key] = "p" + str(len(nodes))
            z = coverage(h["original"])
            add(
                ET.SubElement(g, "node", id=nodes[key]),
                kind="readout",
                label=f"{key[0]} {label}",
                window=key[0],
                position=label,
                readable=z["readable"],
                observed=z["observed"],
            )
    for t, r in enumerate(doc["rows"]):
        for k, mode in enumerate(MODES):
            h = r[mode]
            if "left" not in h:
                continue
            key = (r["window"], h["left"], h["right"])
            add(
                ET.SubElement(
                    g, "edge", id=f"c{t}_{k}", source="e" + str(t), target=nodes[key]
                ),
                grade=h["grade"],
                metric=mode,
                crossed=h["crossed"] if mode == "exception" else None,
                **{n: v[mode] for n, v in zip(NAMES, metric(h), strict=True)},
            )
    ET.indent(root)
    return ET.tostring(root, encoding="unicode", xml_declaration=True) + "\n"


def save(base, report, html):
    doc = document(report)
    store.save_rows(base / "changes.csv", list(records(doc)))
    (base / "changes.graphml").write_text(graph(doc), encoding="utf-8")
    if html:
        (base / "changes.html").write_text(
            web.render(store.encode(doc), "changes"), encoding="utf-8"
        )


def pct(v):
    return f"{v * 100:+.2f}" if v is not None else "--"


def show(doc, edit=None, window=None):
    if edit and window:
        raise ValueError("Choose an edit or a window")
    rows = [
        r
        for r in doc["rows"]
        if (not edit or r["edit"] == edit) and (not window or r["window"] == window)
    ]
    if not rows:
        raise ValueError("Unknown edit or region")
    print("Model predictions   Shifts in protection at a pair")
    print("A first batch of 64 chose each pair. Two later batches of 64 checked it.")
    print(
        "A measured original can show coverage. It cannot confirm an edited prediction."
    )
    if not window and not edit:
        sizes = sorted({len(r["changes"]) for r in rows})
        for n in sizes:
            a = [r for r in rows if len(r["changes"]) == n]
            choices = [r for r in a if "left" in r["within"]]
            hit = [r for r in choices if keep(r, "within")]
            strict = [r for r in hit if r["within"]["grade"] == "both"]
            print(f"\nBases changed per sequence   {n}")
            print(
                f"  Edits   {len(a):,}    Pair comparisons   {sum(r['pairs'] for r in a):,}"
            )
            print(
                f"  Right given left   {len(choices)} chosen. {len(hit)} needed pairs twice at {doc['points']:g} points."
            )
            print(
                f"  Distinct pairs   {len(groups(hit, 'within'))}    Regions   {len(set(r['window'] for r in hit))}"
            )
            print(f"  {len(strict)} needed both versions twice.")
            need = Counter(r["window"] for r in strict)
            if need:
                print(
                    "  Edits by window    "
                    + "   ".join(
                        f"{k} {n}"
                        for k, n in sorted(need.items(), key=lambda q: (-q[1], q[0]))
                    )
                )
            e = [r["exception"] for r in a if "left" in r["exception"]]
            print(
                f"  Separate search for exceptions to one-way shifts   {len(e)} chosen."
            )
            print(
                f"  Same sign in both checks   {sum(z['same_sign'] for z in e)}. With batches crossed   {sum(z['crossed'] for z in e)}."
            )
        return
    if window:
        print(f"\n{window}   Right given left    Difference in percentage points")
        print("Edit                Left Right     First    Check 1    Check 2   Result")
        for r in sorted(
            rows,
            key=lambda v: (
                v["within"].get("left", -1),
                v["within"].get("right", -1),
                v["edit"],
            ),
        ):
            h = r["within"]
            if "left" not in h:
                print(f"{r['edit']:<20} {GRADE[h['grade']]}   {r['status']}")
                continue
            amounts = " ".join(f"{pct(v['within']):>9}" for v in metric(h))
            print(
                f"{r['edit']:<20}{h['left']:4} {h['right']:5} {amounts}   {GRADE[h['grade']]}"
            )
        return
    r = rows[0]
    print(f"\n{edit}   {r['pairs']:,} pairs tested   {r['status']}   {r['grid']}")
    print(
        "L, R   left and right protection. R|L   right among those protected on the left."
    )
    print(
        "Exception   positive if 00 and 11 gained as 01 and 10 fell. Negative for the reverse."
    )
    for k, label in zip(
        MODES, ("Right given left", "One-way shift exceptions"), strict=True
    ):
        h = r[k]
        print(
            f"\n{label}    {GRADE[h['grade']]}    {h['candidates']:,} pilot candidates"
        )
        if "left" not in h:
            continue
        print(
            f"Sites    {h['left']}  {h['right']}     Differences in percentage points"
        )
        print("Batch      Original       Edited       L      R     R|L   Exception")
        for j, (x, y) in enumerate(h["blocks"]):
            v = changes((x, y))

            def frac(h):
                return f"{h[3]}/{h[2] + h[3]}" if h[2] + h[3] else "--"

            print(
                f"{('First', 'Check 1', 'Check 2')[j]:10}{frac(x):>8} {frac(y):>11}  {pct(v['left']):>6} {pct(v['right']):>6} {pct(v['within']):>7} {pct(v['exception']):>8}"
            )
        if k == "exception":
            print(
                f"Crossed batches    {pct(h['cross_bc'])}  {pct(h['cross_cb'])} points"
            )
        else:
            print(
                "Needed in checks 1 and 2   "
                + " / ".join(z or "small group" for z in h["keep"][1:])
            )
            x, y = h["blocks"][1]
            print("First check   Pattern order 00  01  10  11")
            print("  Original                 " + " ".join(f"{v:3}" for v in x))
            print("  Edited                   " + " ".join(f"{v:3}" for v in y))
            print(
                "  Right among left counts only molecules with a protected left position."
            )
        if h["original"]:
            c = coverage(h["original"])
            print(
                f"Original measurements   {c['readable']}/{c['observed']} readable at both, {c['members']} left protected among those."
            )
        else:
            print("Original measurements unavailable.")
    print(
        "Zero means one-way shifts are compatible with these counts. Sampling can mimic exceptions."
    )
