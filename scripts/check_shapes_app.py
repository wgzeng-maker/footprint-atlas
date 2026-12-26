"""Test the packaged workflow against the study tables, including all abstentions."""

import argparse
from collections import Counter
from math import isclose
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from footprint_atlas import (  # noqa: E402
    __version__,
    data,
    store,
    within_scan as scan,
    within_report,
    web,
)
from shapes import terminal  # noqa: E402

CASES = (
    "R02-G1404T",
    "R02-G1404A",
    "R01-G922A",
    "R02-A1392T",
    "W66-C916T",
    "R02-T1447A",
)
DEST = ROOT / "shapes"


def check(test, message):
    if not test:
        raise ValueError(message)


def compare(a, b, label):
    if isinstance(a, dict):
        for key in a:
            check(key in b, f"{label} missing field {key}")
            compare(a[key], b[key], label + " " + key)
    elif isinstance(a, list):
        for j, (v, w) in enumerate(zip(a, b, strict=True)):
            compare(v, w, f"{label} {j}")
    elif isinstance(a, float):
        check(
            b is not None and isclose(a, b, rel_tol=2e-9, abs_tol=1e-10),
            f"{label} {a} vs {b}",
        )
    else:
        check(a == b, f"{label} expected {a}, found {b}")


def verify(doc, prior):
    check(doc["looks"] == 5 and doc["extra"], "Archive corrections")
    index = terminal.archive()
    candidates = []
    bound = []
    for study, a, b in zip(index["edits"], doc["edits"], prior["edits"], strict=True):
        key = a["edit"]
        check(key == b["edit"] == study["edit"], "Order mismatch")
        check(study["status"] == a["status"], "Status mismatch")
        if not study["qualified"]:
            compare(study, a, key)
            compare(study, b, key)
            continue
        check(
            b["n"] == 128 and b["adjusted"] > 0.05 and b["block_adjusted"] > 0.05,
            "Initial directions",
        )
        if a["n"] > 128:
            compare(a["initial"], b, key)
        else:
            compare(a, b, key)
        for i, r in enumerate(study["groups"]):
            for k in ("stage", "n", "drop", "u", "v", "row_p", "block_p"):
                r.pop(k, None)
            g = a["groups"][i]
            check(
                b["groups"][i]["row_bound"] is None and g["block_bound"] is None,
                "Unexpected support",
            )
            if g["row_bound"]:
                check(
                    g["direction"] in {"must decrease", "either direction"},
                    "Unexpected direction",
                )
                check(
                    (g["direction"] == "either direction")
                    == (float(r["low"]) < r["orig"] < float(r["high"])),
                    "Conditional rate span",
                )
                bound.append((key, i, g["direction"] == "either direction"))
        if study.pop("candidate"):
            candidates.append(key)
        compare(study, a, key)
    check(candidates == ["R02-G1404T"], "Directional result")
    check(
        len(bound) == 4 and [k for k, i, b in bound if b] == candidates,
        "Conditional results",
    )
    n = Counter(z["status"] for z in doc["edits"])
    check(
        n
        == {
            "row candidate": 1,
            "signs only": 128,
            "did not repeat": 590,
            "no selection": 23,
        },
        "Archive totals",
    )


def products(doc, write):
    rows = [r for r in doc["edits"] if r["edit"] in CASES]
    check(len(rows) == len(CASES), "Missing example")
    names = {r["window"] for r in rows}
    windows = [w for w in doc["windows"] if w["window"] in names]
    small = dict(
        doc,
        edits=rows,
        windows=windows,
        source="archive",
        focus=CASES[0],
        region=None,
        sample=True,
        version=__version__,
        panel=len(doc["edits"]),
    )
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        html = web.render(store.encode(small), view="within")
        (p / "within.html").write_text(html, encoding="utf-8", newline="")
        copies = [r for r in doc["edits"] if r["window"] == "R02"]
        graph = p / "R02.graphml"
        within_report.graph(graph, copies)
        root = ElementTree.parse(graph)
        size = sum(bool(q["qualified"]) for q in copies)
        check(
            len(root.findall(".//{*}node")) == len(copies) + 4 * size, "Network nodes"
        )
        check(len(root.findall(".//{*}edge")) == 4 * size, "Network edges")
        for name in ("within.html", "R02.graphml"):
            content = (p / name).read_bytes()
            if write:
                (DEST / name).write_bytes(content)
            else:
                check(content == (DEST / name).read_bytes(), "Rebuild " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Regenerate public examples"
    )
    args = parser.parse_args()
    blocks = data.checked(data.files("archive"), "predicted")
    doc = scan.run(blocks, "archive")
    verify(doc, scan.run(blocks, "archive", base_only=True))
    products(doc, args.write)
    print(
        "Verified archive replay for every single edit, both depths, six interactive examples and the R02 network."
    )


if __name__ == "__main__":
    main()
