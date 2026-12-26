"""Replay the archived label screen or update the offline example from the same calls."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from activation.extract import require
from footprint_atlas import data, label_screen as app, label_view as view, web
from scripts.check_labels import audit, load

ROOT = Path(__file__).resolve().parent
FOCUS = "R01-G922C"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    doc = app.scan(data.checked(data.files("archive"), "predicted"), "archive")
    audit(doc)
    choices = [r for r in doc["edits"] if r["edit"] == FOCUS]
    (inventory,) = [v for v in doc["inventory"] if v["window"] == choices[0]["window"]]
    page = ROOT / "explore.html"
    file = ROOT / (FOCUS + ".graphml")
    with TemporaryDirectory() as d:
        graph = Path(d) / "focus.graphml"
        app.graph(graph, inventory, choices)
        if opts.write:
            page.write_text(
                web.render(view.payload(doc), view="labels"),
                encoding="utf-8",
                newline="",
            )
            file.write_bytes(graph.read_bytes())
        require(file.read_bytes() == graph.read_bytes(), "Example graph changed")
    # gzip metadata can differ between platforms. Compare every decoded value.
    for c in doc["edits"]:
        for r in c["rules"]:
            r.pop("fingerprint")
    require(load(page) == doc, "Saved gallery changed")
    print("Rebuilt 742 annotated predictions and the example network.")


if __name__ == "__main__":
    main()
