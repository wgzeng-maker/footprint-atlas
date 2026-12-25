"""View a whole variant panel as signed changes, retaining one shared original."""

import argparse
from collections import defaultdict
from html import escape
import csv
from dataclasses import dataclass
from pathlib import Path
import math
import re
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from scripts.atlas_svg import Figure, INK, MUTED, TEAL, OCHRE, PALE  # noqa: E402
from fiber.networks import STATES, REASONS  # noqa: E402


@dataclass
class Entry:
    meta: dict
    states: list

    @property
    def name(self):
        return self.meta["version"]

    @property
    def key(self):
        raw = self.meta.get("substitutions", self.name)
        pos = tuple(map(int, re.findall(r"\d+", raw)))
        return int(self.meta["changes"]), pos, self.name

    def changes(self):
        """Edited minus original in percentage points. Only common groups give two means."""
        fractions = [100 * (float(r["p_alt"]) - float(r["p_ref"])) for r in self.states]
        within = [
            100 * (float(r["outer_alt"]) - float(r["outer_ref"]))
            if r["outer_alt"] != "" and r["outer_ref"] != ""
            else None
            for r in self.states
        ]
        return fractions + within

    def original(self):
        return [
            (r["ref"], r["p_ref"], r["outer_ref"], r["sd_ref"]) for r in self.states
        ]


def load(directory):
    def rows(name):
        with (directory / (name + ".csv")).open(encoding="utf-8", newline="") as f:
            yield from csv.DictReader(f)

    series = defaultdict(list)
    for r in rows("patterns"):
        series[r["region"]].append(r)
    panels = defaultdict(list)
    unique = set()
    for m in rows("edits"):
        key = m["region"]
        if (
            key != m["window"] + "-" + m["version"]
            or key.lower() in unique
            or not re.fullmatch(r"[a-zA-Z0-9][\w.+-]*", key)
        ):
            raise ValueError("Invalid or repeated entry in edits.csv")
        unique.add(key.lower())
        v = Entry(m, series.pop(key, []))
        if m["status"] == "usable":
            if [a["state"] for a in v.states] != list(STATES):
                raise ValueError("Incomplete group table for " + key)
            for t in ("ref", "alt"):
                if sum(int(r[t]) for r in v.states) != int(m["n_" + t]):
                    raise ValueError("Group total disagrees for " + key)
                for r in v.states:
                    count = int(r[t])
                    if count < 0 or not math.isclose(
                        float(r["p_" + t]), count / int(m["n_" + t]), abs_tol=1e-10
                    ):
                        raise ValueError("Group proportion disagrees for " + key)
                    for col in ("outer_", "sd_"):
                        val = r[col + t]
                        if (count >= 5) != (val != "") or (
                            val != "" and not 0 <= float(val) <= 1
                        ):
                            raise ValueError(
                                "Invalid or unsupported group statistic for " + key
                            )
        elif m["status"] != "unresolved" or v.states:
            raise ValueError("Unexpected group table for " + key)
        panels[m["window"]].append(v)
    if series or not panels:
        raise ValueError("Orphaned patterns or empty input")
    if len({k.lower() for k in panels}) != len(panels):
        raise ValueError("Window names differ only by case")
    for entries in panels.values():
        entries.sort(key=lambda item: item.key)
        known = [e.original() for e in entries if e.states]
        if known and any(group != known[0] for group in known):
            raise ValueError("The original distribution differs between edits")
        if any(
            len({e.meta[k] for e in entries}) != 1
            for k in (
                "center",
                "guard",
                "radius",
                "threshold",
                "left",
                "right",
                "outer_left",
                "outer_right",
            )
        ):
            raise ValueError("Cannot combine different analysis grids")
    return panels


def value(x):
    if x is None:
        return "--"
    return f"{x:+.1f}" if abs(x) >= 0.05 else "0.0"


def title(entries):
    m = entries[0].meta
    return f"{m['window']}    {len(entries)} edits    {m.get('source', 'SMFNet simulation')}"


def settings(m):
    guard = int(m["guard"])
    text = f"{guard} bases" if guard >= 0 else "off"
    return f"Center {m['center']}   |   {m['radius']} bases per flank   |   High at {m['threshold']}%   |   Buffer {text}"


def retained(m):
    return f"Original grid    Left {m['left']}/{m['left_targets']}    Right {m['right']}/{m['right_targets']}    Outside {int(m['outer_left']) + int(m['outer_right'])}/{m['outer_targets']} positions after filtering"


def text(entries):
    width = max(12, max(len(e.name) for e in entries))
    print(title(entries))
    print(settings(entries[0].meta))
    print(retained(entries[0].meta))
    if not any(e.states for e in entries):
        for reason in sorted({e.meta.get("reason") or "few_sites" for e in entries}):
            print(reason + "    " + REASONS[reason])
        for e in entries:
            print(
                f"{e.name:<{width}}    unresolved    {e.meta.get('reason') or 'few_sites'}"
            )
        return
    print("Edited minus original in percentage points. LL = low left and low right.")
    print(" " * width + "     Change in group share       Outside change within group")
    print(f"{'Edit':<{width}}" + 2 * "".join(k.rjust(8) for k in STATES))
    for e in entries:
        vals = "".join(value(x).rjust(8) for x in e.changes())
        print(
            f"{e.name:<{width}}"
            + (vals or "    unresolved    " + (e.meta.get("reason") or "few_sites"))
        )
    print("Outside requires at least five draws in the group on both versions.")
    print("-- = insufficient draws. Each comparison reuses the same original.")


def color(x):
    if x is None:
        return "#e5ebf0", MUTED
    if abs(x) < 0.05:
        return "#ffffff", MUTED
    base = TEAL if x > 0 else OCHRE
    f = min(abs(x) / 30, 1)
    rgb = [round(255 * (1 - f) + int(base[j : j + 2], 16) * f) for j in (1, 3, 5)]

    # Darken text on light cells. Use white only when it provides better contrast.
    def linear(v):
        s = v / 255
        return s / 12.92 if s <= 0.04045 else ((s + 0.055) / 1.055) ** 2.4

    luminance = sum(c * linear(v) for c, v in zip((0.2126, 0.7152, 0.0722), rgb))
    ink = "#ffffff" if luminance < 0.179 else "#000000" if luminance < 0.30 else INK
    return "#" + "".join(f"{v:02x}" for v in rgb), ink


def short(name, n):
    return name if len(name) <= n else name[: n - 1] + "…"


def unsupported(entries):
    m = entries[0].meta
    heading = f"{short(m['window'], 23)}    ·    {len(entries)} unresolved edits"
    f = Figure(351, heading, REASONS["few_sites"])
    f.text(36, 53, heading, 31, INK, 700)
    f.text(
        36,
        91,
        m.get("source", "SMFNet simulation") + "    ·    " + settings(m),
        18,
        MUTED,
    )
    f.line(36, 115, 1084)
    for i, (name, got, total) in enumerate(
        [
            ("Left flank", int(m["left"]), m["left_targets"]),
            ("Right flank", int(m["right"]), m["right_targets"]),
            (
                "Outside",
                int(m["outer_left"]) + int(m["outer_right"]),
                m["outer_targets"],
            ),
        ]
    ):
        x = 204 + 356 * i
        f.rect(x - 156, 137, 312, 107, "#ffebce" if got < 5 else "#e6f4f1", 12)
        f.text(x, 173, name, 20, INK, 700, "middle")
        f.text(
            x,
            218,
            f"{got} of {total} retained",
            24,
            OCHRE if got < 5 else TEAL,
            700,
            "middle",
        )
    f.text(
        36,
        289,
        "Each of the three areas needs at least five positions after filtering.",
        21,
        INK,
        700,
    )
    f.text(
        36,
        324,
        "This window cannot support the grouping. The graph keeps each edit without assigning any pattern.",
        19,
        MUTED,
    )
    return f.render()


def graphic(entries):
    if all(
        not e.states and (e.meta.get("reason") or "few_sites") == "few_sites"
        for e in entries
    ):
        return unsupported(entries)
    m = entries[0].meta
    n = len(entries)
    h = 415 + 38 * n
    headline = f"{short(m['window'], 23)}    ·    Comparing {n} " + (
        "edit" if n == 1 else "edits"
    )
    f = Figure(
        h,
        headline,
        "Each row compares one prediction with the same original. The left group of four columns shows changes in frequency. The right group shows changes in protection outside the flanks within each pattern.",
    )
    f.text(36, 53, headline, 31, INK, 700)
    f.text(
        36,
        91,
        m.get("source", "SMFNet simulation")
        + "    ·    Edited minus original in percentage points",
        20,
        MUTED,
    )
    f.text(36, 128, settings(m), 19, INK)
    f.text(36, 158, retained(m), 18, MUTED)
    f.line(36, 178, 1084)
    for j, t in enumerate(["Change in group share", "Outside change within group"]):
        x = 408 + 455 * j
        f.text(x, 218, t, 21, INK, 700, "middle")
        for i, k in enumerate(STATES):
            f.text(x + (i - 1.5) * 100, 254, STATES[k], 16, MUTED, 700, "middle")
    f.text(36, 254, "Edit", 18, INK, 700)
    for j, e in enumerate(entries):
        y = 285 + j * 38
        f.svg.append("<g><title>" + escape(e.name) + "</title>")
        f.text(36, y + 6, short(e.name, 16), 17, INK, 700)
        if not e.states:
            f.rect(210, y - 17, 852, 34, "#e5ebf0", 6)
            reason = e.meta.get("reason") or "few_sites"
            f.text(233, y + 6, "Unresolved. " + REASONS[reason], 16, MUTED)
        for i, x in enumerate(e.changes()):
            mid = 258 + 100 * (i % 4) + 455 * (i // 4)
            bg, fg = color(x)
            r = e.states[i % 4]
            tip = f"{e.name} · {STATES[r['state']]} · Original {r['ref']}/128 · Edited {r['alt']}/128"
            if i >= 4:

                def means(k):
                    val = r["outer_" + k]
                    return "unresolved" if val == "" else f"{float(val):.1%}"

                tip += f" · Outside {means('ref')} to {means('alt')}"
            f.svg.append("<g><title>" + escape(tip) + "</title>")
            f.rect(mid - 48, y - 17, 96, 34, bg, 5, PALE)
            f.text(mid, y + 6, value(x), 17, fg, 700, "middle")
            f.svg.append("</g>")
        f.svg.append("</g>")
    f.line(36, h - 111, 1084)
    f.text(
        36,
        h - 78,
        "Left and right labels define the groups. Outside means positions beyond both flanks.",
        19,
        INK,
        700,
    )
    f.text(
        36,
        h - 48,
        "Each comparison uses 128 draws per version. A dash means fewer than five in a group on either version.",
        17,
        MUTED,
    )
    f.text(
        36,
        h - 21,
        "Green indicates an increase and brown a decrease. Color saturates at 30 points. Small changes can be noise.",
        17,
        MUTED,
    )
    return f.render()


def graphml(entries):
    """Bipartite frequency graph. Do not count the original afresh for each edit."""
    doc = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    keys = {
        "graph": {
            "string": ["source", "window"],
            "int": [
                "center",
                "guard",
                "threshold",
                "radius",
                "left",
                "right",
                "outer_left",
                "outer_right",
            ],
        },
        "node": {
            "string": ["label", "kind", "status", "reason", "substitutions"],
            "int": ["draws"],
        },
        "edge": {
            "int": ["count"],
            "double": ["fraction", "outside_mean", "outside_sd"],
        },
    }
    for scope, kinds in keys.items():
        for datatype, names in kinds.items():
            for k in names:
                ET.SubElement(
                    doc,
                    "key",
                    {"id": k, "for": scope, "attr.name": k, "attr.type": datatype},
                )

    def prop(node, k, v):
        if v != "":
            ET.SubElement(node, "data", key=k).text = str(v)

    m = entries[0].meta
    g = ET.SubElement(doc, "graph", id="overview", edgedefault="undirected")
    prop(g, "source", m.get("source", "SMFNet simulation"))
    for key in ["window"] + keys["graph"]["int"]:
        prop(g, key, m[key])
    representative = next((e for e in entries if e.states), None)
    if representative:
        for k, label in STATES.items():
            node = ET.SubElement(g, "node", id=k)
            prop(node, "label", label)
            prop(node, "kind", "predicted pattern")
    links = []
    for i, entry in enumerate([representative] + entries):
        code = "wt" if i == 0 else f"edit{i}"
        t = "ref" if i == 0 else "alt"
        node = ET.SubElement(g, "node", id=code)
        prop(node, "kind", "DNA version")
        prop(node, "label", "WT" if i == 0 else entry.name)
        prop(node, "status", "usable" if entry and entry.states else "unresolved")
        if i:
            prop(
                node,
                "substitutions",
                entry.meta.get("substitutions", "|".join(map(str, entry.key[1]))),
            )
        if not entry or not entry.states:
            if i:
                prop(node, "reason", entry.meta.get("reason") or "few_sites")
            continue
        prop(node, "draws", entry.meta["n_" + t])
        for r in entry.states:
            if int(r[t]):
                links.append((code, t, r))
    for code, t, r in links:
        edge = ET.SubElement(g, "edge", source=code, target=r["state"])
        for k, column in [
            ("count", ""),
            ("fraction", "p_"),
            ("outside_mean", "outer_"),
            ("outside_sd", "sd_"),
        ]:
            prop(edge, k, r[column + t])
    ET.indent(doc)
    return ET.tostring(doc, encoding="unicode", xml_declaration=True) + "\n"


def export(panels, dest):
    dest.mkdir(parents=True, exist_ok=False)
    with (dest / "index.csv").open("w", encoding="utf-8", newline="") as stream:
        idx = csv.writer(stream, lineterminator="\n")
        idx.writerow(["window", "edits", "usable", "unresolved", "svg", "graphml"])
        for name, entries in panels.items():
            base = "window-" + name
            ok = sum(bool(e.states) for e in entries)
            for suffix, render in ((".svg", graphic), (".graphml", graphml)):
                (dest / (base + suffix)).write_text(render(entries), encoding="utf-8")
            idx.writerow(
                [
                    name,
                    len(entries),
                    ok,
                    len(entries) - ok,
                    base + ".svg",
                    base + ".graphml",
                ]
            )
    print(f"Exported {len(panels)} window overviews and networks. See index.csv.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=HERE / "results/default")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    try:
        export(load(a.results), a.out)
    except (OSError, KeyError, ValueError) as exc:
        ap.error(str(exc))
