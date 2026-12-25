"""Read, display and export measured pattern frequencies without model downloads."""

import argparse
import csv
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent))
from scripts.atlas_svg import Figure, INK, TEAL, OCHRE, MUTED, PALE  # noqa: E402

RADII = (64, 128, 192)
THRESHOLDS = (35, 50, 65)
STATES = {
    "LL": "low / low",
    "LH": "low / high",
    "HL": "high / low",
    "HH": "high / high",
}
VERSIONS = {"ref": "Reference", "alt": "Alternative"}
REASONS = {
    "few_draws": "Need at least 192 model draws on each DNA version.",
    "grid_changed": "The two DNA versions have different sets of readable positions.",
    "missing_calls": "Some predictions are missing in the first 192 draws.",
    "few_sites": "Each flank and the combined outer region need five retained positions.",
}


def data():
    """Load only aggregate counts. No raw molecule calls or machine learning code."""

    def rows(name):
        with (HERE / "results" / (name + ".csv")).open(newline="") as f:
            return list(csv.DictReader(f))

    def key(r):
        return r["region"], int(r["radius"]), int(r["threshold"])

    panels = {key(r): (r, []) for r in rows("patterns")}
    for r in rows("states"):
        panels[key(r)][1].append(r)
    for meta, group in panels.values():
        if meta["status"] == "unresolved" and not group:
            continue
        if [x["state"] for x in group] != list(STATES) or any(
            sum(int(x[t]) for x in group) != int(meta["n_" + t]) for t in VERSIONS
        ):
            raise ValueError("Inconsistent pattern counts")
    return panels


def inner(x):
    return f"{float(x):.1%}" if x != "" else "--"


def table(panels, key, radius=128, threshold=50):
    try:
        m, states = panels[key, radius, threshold]
    except KeyError as exc:
        raise ValueError("Choose a scored region and supported settings") from exc
    print(f"GM12878    Region {key}    Measured molecules grouped by their flanks")
    print(
        f"Use positions 33 to {radius} bases away. High = at least {threshold}% protected calls."
    )
    print(
        f"Usable positions    left {m['left']}/{m['left_targets']}    right {m['right']}/{m['right_targets']}"
    )
    if not states:
        print(
            "Unresolved. Each flank and each outer side needs five complete positions."
        )
        return
    print(
        f"\nLeft / right     Reference (n={m['n_ref']})   Alternative (n={m['n_alt']})    Outside protection"
    )
    print(
        "                  Count    Share       Count    Share       Ref (SD)      Alt (SD)"
    )
    for r in states:
        print(
            f"  {STATES[r['state']]:<16}{r['ref']:>4}   {float(r['p_ref']):>6.1%}"
            f"        {r['alt']:>4}   {float(r['p_alt']):>6.1%}   {inner(r['outer_ref']):>5} ({inner(r['sd_ref'])})    {inner(r['outer_alt']):>5} ({inner(r['sd_alt'])})"
        )
    print(
        f"\nOutside = average beyond {radius} bases in the same group. -- means fewer than 5."
    )
    print("SD is the spread across individual molecules in that group.")
    print(
        f"Reference minus alternative outside    {100 * float(m['difference']):+.2f} percentage points"
    )
    print(
        f"  Within shared proportions   {100 * float(m['within']):+.2f}    Remaining   {100 * float(m['remaining']):+.2f}"
    )
    print("The labels describe calls, without assigning a protein or a time order.")
    print("\nSensitivity    reference minus alternative in percentage points")
    print("Radius  Cutoff     Low/low    Low/high   High/low   High/high")
    for a in RADII:
        for b in THRESHOLDS:
            _, cells = panels[key, a, b]
            text = "".join(f"{100 * float(r['delta']):+11.1f}" for r in cells)
            print(f" {a:>4}    {b:>2}%   {text or '   unresolved'}")


def graphic(m, states):
    """Frequency-weighted branches. Zero counts have labels and no edge."""
    key = m["region"]
    model = "version" in m
    source = m.get("source", "SMFNet simulation" if model else "Measured GM12878")
    versions = {"ref": "Original", "alt": "Edited"} if model else VERSIONS
    header = (
        f"{m['window']}  ·  {m['version']}    |    Simulated protection patterns"
        if model
        else f"Region {key}    ·    How often does each pattern occur?"
    )
    if model and len(key) > 19:
        header = key if len(key) <= 32 else key[:31] + "…"
        header += "    |    Predicted patterns"
    fig = Figure(
        770,
        header,
        "Two DNA versions connect to the same four groups. Edge width increases with the fraction of molecules. Percentages outside the flanks use the same molecules in each row.",
    )
    fig.text(36, 53, header, 24 if len(key) > 19 else 30, INK, 700)
    fig.text(
        36,
        90,
        {
            "SMFNet simulation": "SMFNet model draws in mouse cells. The edited sequence has no experimental measurement here.",
            "Measured GM12878": "Natural DNA versions in GM12878. Each molecule contributes to one row.",
            "Synthetic example": "Artificial software example. No experimental data or model inference.",
            "Supplied predictions": "User-supplied predictions. Only the first 192 draws per DNA version enter the analysis.",
        }[source],
        20,
        MUTED,
    )
    fig.text(
        36,
        127,
        f"Center at base {m['center']}    ·    {m['radius']} bases per flank    ·    {int(m['sites']) - int(m['retained'])} sites masked    ·    High means at least {m['threshold']}% protected"
        if model
        else f"Each flank spans 33 to {m['radius']} bases from the variant. High means at least {m['threshold']}% of its calls show protection.",
        19,
        INK,
    )
    fig.line(36, 151, 1084)
    if not states:
        fig.text(560, 364, "Unresolved", 32, OCHRE, 700, "middle")
        fig.text(
            560,
            410,
            REASONS[m.get("reason") or "few_sites"]
            if model
            else "Each flank and each outer side needs five complete positions.",
            22,
            MUTED,
            400,
            "middle",
        )
        fig.text(
            560,
            450,
            f"Original   {m['sites']} sites, {m['original_rows']} draws      Edited   {m['edited_sites']} sites, {m['edited_rows']} draws"
            if model
            and m.get("reason") in {"few_draws", "grid_changed", "missing_calls"}
            else f"Left flank   {m['left']} of {m['left_targets']}      Right flank   {m['right']} of {m['right_targets']}",
            20,
            INK,
            700,
            "middle",
        )
        return fig.render()
    for x, label in [(486, "Left flank"), (634, "Right flank")]:
        fig.text(x, 191, label, 19, INK, 700, "middle")
    for x, label, color in [
        (315, versions["ref"], TEAL),
        (805, versions["alt"], OCHRE),
    ]:
        fig.text(x, 191, label, 19, color, 700, "middle")
    for idx, r in enumerate(states):
        y = 247 + 103 * idx
        for t, col, dx, body in (("ref", TEAL, 0, 315), ("alt", OCHRE, 1, 805)):
            x = 175 if not dx else 945
            end = 420 if not dx else 700
            share = float(r["p_" + t])
            middle = 208 if not dx else 912
            if share > 0:
                fig.svg.append(
                    f'<path d="M{x} 402 C{middle + (-1 if dx else 1) * 25} 402 {middle} {y} {middle + (-1 if dx else 1) * 55} {y} H{end}" '
                    f'stroke="{col}" stroke-width="{2 + share * 23:.3f}" stroke-opacity="0.75" fill="none"/>'
                )
            fig.rect(body - 76, y - 32, 152, 64, "#ffffff", 9, PALE)
            fig.text(body, y - 4, f"{r[t]}  ·  {share:.1%}", 19, col, 700, "middle")
            outside = inner(r["outer_" + t])
            fig.text(body, y + 20, "Outside " + outside, 16, MUTED, 400, "middle")
        fig.rect(419, y - 37, 282, 74, "#ffffff", 12, PALE)
        for i, code in enumerate(r["state"]):
            xx = 486 + 148 * i
            high = code == "H"
            fig.rect(xx - 55, y - 21, 110, 42, INK if high else "#e5ebf0", 8)
            fig.text(
                xx,
                y + 7,
                "High" if high else "Low",
                20,
                "#ffffff" if high else INK,
                700,
                "middle",
            )
    for t, x, c in (("ref", 32, TEAL), ("alt", 944, OCHRE)):
        fig.rect(x, 341, 144, 122, c, 15)
        fig.text(x + 72, 376, versions[t], 18, "#ffffff", 700, "middle")
        fig.text(x + 72, 418, m["n_" + t], 33, "#ffffff", 700, "middle")
        fig.text(
            x + 72, 444, "draws" if model else "molecules", 17, "#ffffff", 400, "middle"
        )
    fig.line(36, 623, 1084)
    fig.text(
        36,
        661,
        "Read each branch as a count and a share of that DNA version. Empty groups have no branch.",
        19,
        INK,
        700,
    )
    fig.text(
        36,
        696,
        "Outside is the average protection beyond the flanks for that row. A dash means fewer than five observations.",
        18,
        MUTED,
    )
    fig.text(
        36,
        734,
        f"Retained sites     Left  {m['left']} of {m['left_targets']}      Right  {m['right']} of {m['right_targets']}      Outside  {int(m['outer_left']) + int(m['outer_right'])} of {m['outer_targets']}",
        18,
        INK,
        700,
    )
    return fig.render()


def graphml(m, states):
    """GraphML edges report proportions. They have no temporal direction."""
    model = "version" in m
    versions = {"ref": "Original", "alt": "Edited"} if model else VERSIONS
    root = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    props = {
        "region": ("graph", "string"),
        "radius": ("graph", "int"),
        "threshold": ("graph", "int"),
        "status": ("graph", "string"),
        "source": ("graph", "string"),
        "reason": ("graph", "string"),
        "center": ("graph", "int"),
        "guard": ("graph", "int"),
        "outer_left": ("graph", "int"),
        "outer_right": ("graph", "int"),
        "left": ("graph", "int"),
        "right": ("graph", "int"),
        "label": ("node", "string"),
        "kind": ("node", "string"),
        "reference_n": ("node", "int"),
        "alternative_n": ("node", "int"),
        "count": ("edge", "int"),
        "fraction": ("edge", "double"),
        "outside_mean": ("edge", "double"),
        "outside_sd": ("edge", "double"),
    }
    for k, (scope, t) in props.items():
        ET.SubElement(
            root, "key", {"id": k, "for": scope, "attr.name": k, "attr.type": t}
        )

    def prop(elem, k, x):
        ET.SubElement(elem, "data", key=k).text = str(x)

    g = ET.SubElement(root, "graph", edgedefault="undirected", id="patterns")
    prop(
        g,
        "source",
        m.get("source", "SMFNet simulation" if model else "Measured GM12878"),
    )
    if m.get("reason"):
        prop(g, "reason", m["reason"])
    prop(g, "center", m.get("center", 0))
    prop(g, "guard", m.get("guard", 32))
    for k in (
        "region",
        "radius",
        "threshold",
        "status",
        "left",
        "right",
        "outer_left",
        "outer_right",
    ):
        prop(g, k, m[k])
    for t in VERSIONS:
        node = ET.SubElement(g, "node", id=t)
        prop(node, "label", versions[t])
        prop(node, "kind", "DNA version")
    for r in states:
        node = ET.SubElement(g, "node", id=r["state"])
        prop(node, "label", STATES[r["state"]])
        prop(node, "kind", "predicted pattern" if model else "measured pattern")
        prop(node, "reference_n", r["ref"])
        prop(node, "alternative_n", r["alt"])
    for r in states:
        for t in VERSIONS:
            if int(r[t]) == 0:
                continue
            edge = ET.SubElement(g, "edge", source=t, target=r["state"])
            prop(edge, "count", r[t])
            prop(edge, "fraction", r["p_" + t])
            if r["outer_" + t] != "":
                prop(edge, "outside_mean", r["outer_" + t])
                prop(edge, "outside_sd", r["sd_" + t])
    ET.indent(root)
    return ET.tostring(root, encoding="unicode", xml_declaration=True) + "\n"


def export(panels, out, radius=128, threshold=50, key=None):
    selected = [
        value
        for (k, a, b), value in panels.items()
        if (key is None or k == key) and (a, b) == (radius, threshold)
    ]
    if not selected:
        raise ValueError("No record for the requested region and settings")
    out.mkdir(parents=True, exist_ok=False)
    index = []
    for meta, states in selected:
        region = meta["region"]
        stem = f"region-{region}"
        for suffix, draw in (("svg", graphic), ("graphml", graphml)):
            (out / (stem + "." + suffix)).write_text(
                draw(meta, states), encoding="utf-8"
            )
        index.append(
            dict(
                region=region,
                panel=meta["panel"],
                status=meta["status"],
                radius=radius,
                threshold=threshold,
                svg=stem + ".svg",
                graphml=stem + ".graphml",
            )
        )
    with (out / "index.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(index[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(index)
    return len(index), sum(r["status"] == "unresolved" for r in index)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--region", help="One region code. Default is all 83.")
    ap.add_argument("--radius", type=int, choices=RADII, default=128)
    ap.add_argument("--threshold", type=int, choices=THRESHOLDS, default=50)
    ap.add_argument("--out", type=Path, required=True, help="New output directory")
    a = ap.parse_args()
    try:
        n, q = export(data(), a.out, a.radius, a.threshold, a.region)
    except (OSError, ValueError) as e:
        ap.error(str(e))
    print(f"Wrote {n} SVG and GraphML pairs. {q} unresolved. See index.csv.")
