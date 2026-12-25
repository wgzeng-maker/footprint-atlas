"""Adapters and basic file helpers. Use the previous release of the same caller."""

import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "results"
sys.path[:0] = [str(ROOT / "support"), str(ROOT / "whole")]
from dataset import panel  # noqa: E402,F401
from demo import FILES, LEFT, RIGHT, expand  # noqa: E402,F401
from links import Grid  # noqa: E402,F401
from stability import Rules, calls, coordinates, published  # noqa: E402,F401
from vendor import call_states as paper  # noqa: E402,F401
from verify_upstream import verify_local  # noqa: E402,F401


def seed(name):
    return int.from_bytes(
        hashlib.sha256(("footprint-reliability/v1/" + str(name)).encode()).digest()[:8], "big"
    )


def pinned():
    verify_local()
    for row in (HERE / "dependencies.sha256").read_text().splitlines():
        digest, name = row.split("  ", 1)
        if panel.sha(ROOT / name) != digest:
            raise ValueError("Different source dependency " + name)
