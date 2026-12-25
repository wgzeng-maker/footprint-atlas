"""Shared interfaces. Wheels include only the required subset of the research code."""

from pathlib import Path

if (Path(__file__).parent / "_engine").is_dir():
    from ._engine.whole.panel import check, from_json, assay, NAME
    from ._engine.variants.eligibility import (
        Window,
        archived,
        covered,
        demo,
        distance,
        unique,
    )
    from ._engine.variants.predictions import load
    from ._engine.hidden.pairs import scan, cell_counts
    from ._engine.fiber.group_stats import classify, cells, LABELS, MIN_COUNT
else:
    from whole.panel import check, from_json, assay, NAME
    from variants.eligibility import Window, archived, covered, demo, distance, unique
    from variants.predictions import load
    from hidden.pairs import scan, cell_counts
    from fiber.group_stats import classify, cells, LABELS, MIN_COUNT

__all__ = [
    "check",
    "from_json",
    "assay",
    "NAME",
    "Window",
    "archived",
    "covered",
    "demo",
    "distance",
    "unique",
    "load",
    "scan",
    "cell_counts",
    "classify",
    "cells",
    "LABELS",
    "MIN_COUNT",
]
