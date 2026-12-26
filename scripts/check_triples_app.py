"""Compare CLI output with independent recounts and render both public reports."""

import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
from math import isclose
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from triples import terminal  # noqa: E402
from footprint_atlas import (  # noqa: E402
    __version__,
    web,
    data,
    store,
    triple_report as report,
    triple_scan as scan,
    resolution,
    shapes,
    triple_view as view,
)


def require(value, msg):
    if not value:
        raise ValueError(msg)


def match(a, b):
    if isinstance(a, dict):
        require(set(a) == set(b), "Record columns differ")
        for k in a:
            match(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            match(x, y)
    elif isinstance(a, float):
        require(isclose(a, b, abs_tol=1e-10, rel_tol=1e-9), "Number changed")
    else:
        require(a == b, "Call or label changed")


def verify(rows):
    known = {(x["edit"], x["band"]): x for x in terminal.read("links")}
    keys = set()
    for row in rows:
        k = row["edit"], row["band"]
        require(k not in keys, "Repeated nomination")
        keys.add(k)
        match(row, terminal.panel(known[k]))
        e = row["example"]
        if e and e["direction"]:
            # Rebuild both crosses from pooled binomial weights. The scan
            # uses independent multinomial coefficients in the two samples.
            laws = [
                resolution.law(e["original"][i], e["edited"][j])
                for i, j in ((1, 2), (2, 1))
            ]
            require(
                [len(t.weights) for t in laws] == e["support"],
                "Wrong number of possible counts",
            )
            match(e["tails"], [float(t.tail(e["direction"])) for t in laws])
            match(e["minimum"], float(max(t.endpoint(e["direction"]) for t in laws)))
    return keys


def checkgraph(path, rows):
    root = ElementTree.parse(path).getroot()
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    fields = {e.attrib["id"]: e.attrib["for"] for e in root.findall("g:key", ns)}
    nodes = root.findall("g:graph/g:node", ns)
    edges = root.findall("g:graph/g:edge", ns)
    ids = {e.attrib["id"] for e in nodes}
    require(len(nodes) == len(ids), "Duplicate node")
    require(
        len(edges) == len(rows) + sum(12 for r in rows if r["example"]), "Missing group"
    )
    for role, items in (("edge", edges), ("node", nodes)):
        for x in items:
            if role == "edge":
                require(
                    x.attrib["source"] in ids and x.attrib["target"] in ids,
                    "Dangling edge",
                )
            for y in x:
                require(fields[y.attrib["key"]] == role, "Undeclared graph key")


def from_directory(path):
    store.verify(path)
    with gzip.open(path / view.FILE, "rt", encoding="utf-8") as f:
        d = json.load(f)
    require(
        d["source"] == "archive" and d["tests"] == 742 and len(d["windows"]) == 110,
        "Incomplete panel",
    )
    require(len(verify(d["panels"])) == 1484, "Edit count")
    expected = {(t["edit"], t["band"]): report.flat(t, 742) for t in d["panels"]}
    with (path / "screen.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            wanted = expected.pop((row["edit"], row["band"]))
            for k in ("resolution", "support_1", "support_2"):
                require(row[k] == str(wanted[k]), "Wrong diagnostic in screen")
    require(not expected, "Missing comparison in screen")
    labels = Counter(
        view.resolution(t, 742) for t in d["panels"] if t["band"] == "spaced"
    )
    require(
        labels
        == {
            "fixed in at least one check": 77,
            "cutoff unreachable": 617,
            "cutoff attainable": 48,
        },
        "Incorrect attainable counts",
    )
    for w in d["windows"]:
        rows = [r for r in d["panels"] if r["window"] == w["window"]]
        checkgraph(path / "networks" / (w["window"] + ".graphml"), rows)
    counts = Counter()
    with (path / "groups.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            require(
                0
                <= int(row["pair_low"])
                <= int(row["edited_marked"])
                <= int(row["pair_high"])
                <= int(row["edited_n"]),
                "Inconsistent rate",
            )
            counts[row["edit"], row["band"], row["role"]] += int(row["edited_n"])
    require(
        len(counts) == 1484 * 3 and set(counts.values()) == {128}, "Group inventory"
    )
    print(
        "All 742 edits agree with the research archive. Checked 110 graphs and all group denominators."
    )


def gallery(d):
    """All selected triples in a portable, offline gallery without repeated labels."""
    by_edit = {v: i for i, v in enumerate(terminal.CASES)}
    rows = []
    for r in sorted(d["panels"], key=lambda x: by_edit.get(x["edit"], len(by_edit))):
        e = r["example"]
        require(e and e["direction"] and e["observed"], "Missing selection")
        rows.append(
            [r[k] for k in ("window", "edit", "base", "band", "triples", "tied")]
            + [
                e[k]
                for k in (
                    "sites",
                    "rank",
                    "direction",
                    "repeat",
                    "minimum",
                    "support",
                    "tails",
                    "original",
                    "edited",
                )
            ]
            + [e["observed"]["table"], e["observed"]["complete"]]
        )
    return web.render(
        store.encode(dict(d, panels=rows, gallery=True)), view="triples"
    ).encode()


def artifacts():
    blocks = data.checked(data.files("archive"), "predicted")
    sample = dict(
        version=__version__,
        format=scan.FORMAT,
        tests=742,
        source="archive",
        manual=False,
        separation=50,
        guard=5,
        shared=False,
        windows=[],
        panels=[],
        response="middle",
    )
    grids = {w.name: w for w in blocks}
    known = set()
    for edit in terminal.CASES:
        w = grids[edit.split("-")[0]]
        grid = shapes.prepare(w)
        if w.name not in known:
            sample["windows"].append(scan.region(w, grid))
            known.add(w.name)
        picks = scan.select(grid, scan.choices(w, grid, edit))
        sample["panels"].extend(scan.rows(w, grid, picks, 50))
    require(len(verify(sample["panels"])) == 2 * len(terminal.CASES), "Bad excerpt")
    cases = [r for r in sample["panels"] if r["window"] == "W22"]
    with TemporaryDirectory() as directory:
        path = Path(directory) / "W22.graphml"
        report.graph(path, cases, sample["tests"])
        checkgraph(path, cases)
        yield ROOT / "triples" / "W22.graphml", path.read_bytes()
    # Recount from the archived molecules without re-ranking 81 million triples.
    # Full re-selection with the installed CLI is checked via --directory.
    sample["windows"] = [scan.region(w, shapes.prepare(w)) for w in blocks]
    sample["panels"] = [terminal.panel(r) for r in terminal.read("links")]
    require(
        len(sample["windows"]) == 110 and len(sample["panels"]) == 1484,
        "Incomplete gallery",
    )
    yield ROOT / "triples" / "explore.html", gallery(sample)
    manual = scan.run(blocks, "archive", edit="W22-G850C", sites=[513, 827, 1228])
    manual.update(version=__version__, response="right")
    e = manual["panels"][0]["example"]
    actual = view.together(e["edited"])
    proof = next(
        t
        for t in csv.DictReader(
            (ROOT / "quartets" / "results" / "matrices.csv").read_text().splitlines()
        )
        if t["window"] == "W22" and t["tag"] == "G850C"
    )
    require(actual == terminal.split(proof, "actual"), "W22 grouping disagreement")
    require(
        view.shifted(actual, 52) == terminal.split(proof, "alternative"),
        "Wrong three-site alternative",
    )
    yield (
        ROOT / "quartets" / "compare.html",
        web.render(store.encode(manual), view="triples").encode(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--directory", type=Path, help="Existing full triples report")
    opts = parser.parse_args()
    for path, raw in artifacts():
        if opts.write:
            path.write_bytes(raw)
        else:
            require(path.read_bytes() == raw, "Portable report changed")
    if opts.directory:
        from_directory(opts.directory)
    print(
        "Checked all 742 edits in the gallery, the W22 graph and the manual counterexample."
    )


if __name__ == "__main__":
    main()
