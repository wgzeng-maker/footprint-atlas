"""Use the existing Atlas loaders, screen settings and missingness controls."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
sys.path.insert(1 if sys.path and Path(sys.path[0]).resolve() == HERE else 0, str(ROOT / "whole"))
import panel  # noqa: E402

if Path(panel.__file__).resolve() != ROOT / "whole/panel.py":
    raise ImportError("Expected the adjacent whole/panel.py")


def masks(w, n=128):
    from discovery import Settings, seed
    from score import make_masks

    return make_masks(w.ref.observed, n, seed(w, Settings()))


def check_inputs():
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        want, path = line.split("  ", 1)
        panel.check(panel.sha(ROOT / path) == want, f"Input mismatch for {path}")
