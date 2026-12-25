"""Make a standalone, offline excerpt of the mouse report with full-panel ranks."""

import argparse
from dataclasses import asdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from footprint_atlas import __version__, data, store, workflow, reference  # noqa: E402
from footprint_atlas.design import Settings, plan  # noqa: E402
from footprint_atlas.web import render  # noqa: E402

EXAMPLE = ROOT / "docs/example.html"


def include(window, edit):
    return window in {"W12", "W13", "W17"} or edit in {"R01-G922T", "R01-C930A"}


def payload():
    cfg = Settings()
    blocks = data.checked(data.files("archive"), cfg.mode)
    decisions = [d for d in plan(blocks, cfg) if include(d["window"], d["edit"])]
    lookup = {d["edit"]: d for d in decisions}
    shown = []
    originals = {}
    for block in blocks:
        for tag in sorted(block.edits):
            code = block.key(tag)
            if code in lookup:
                row, _, _ = workflow.comparison(
                    block, tag, cfg, "predicted", pilot=lookup[code], sensitivity=True
                )
                if block.name not in originals:
                    originals[block.name] = reference.ref_record(block, cfg)
                reference.attach(row, block, cfg)
                shown.append(row)
    return dict(
        version=__version__,
        portable=True,
        settings=asdict(cfg),
        decisions=decisions,
        records=shown,
        originals=originals,
    )


def check_full(report):
    excerpt = payload()
    if report["settings"] != excerpt["settings"] or not report.get("check_annotations"):
        raise ValueError("Use the default archive with --sensitivity")
    chosen = [d for d in report["decisions"] if include(d["window"], d["edit"])]
    for name, values in excerpt["originals"].items():
        if values != {
            k: v for k, v in report["originals"][name].items() if k != "counts"
        }:
            raise ValueError("Reference readings disagree with main report")
    shown = [
        {k: x for k, x in r.items() if k not in ("graph", "counts")}
        for r in report["records"]
        if include(r["window"], r["edit"])
    ]
    if store.encode([chosen, shown]) != store.encode(
        [excerpt["decisions"], excerpt["records"]]
    ):
        raise ValueError("The compact viewer disagrees with the main report")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    data = payload()
    html = render(store.encode(data))
    if a.check:
        if html != EXAMPLE.read_text(encoding="utf-8"):
            raise ValueError(
                "Regenerate the portable example with python3 scripts/example.py"
            )
    else:
        EXAMPLE.write_text(html, encoding="utf-8")
    print(len(data["records"]), "simulated comparisons in the portable viewer.")


if __name__ == "__main__":
    main()
