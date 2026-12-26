"""Frozen case tables and reporting helpers. Standard library only."""

import gzip
import json
from pathlib import Path
from patches.tables import emit as _emit

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
ROOT = HERE.parent
PARTS = ("r00-02", "r03-06", "r07-09", "w")
FORMAT = "footprint-atlas/combinations/1"


def emit(name, records, write):
    _emit(name, list(records), write, OUT)


def select(name):
    if name.startswith("W"):
        return "w"
    return "r00-02" if name < "R03" else "r03-06" if name < "R07" else "r07-09"


def save(document, write):
    for key in PARTS:
        payload = dict(
            document,
            windows=[w for w in document["windows"] if select(w["window"]) == key],
        )
        op = OUT / (key + ".json.gz")
        if write:
            OUT.mkdir(parents=True, exist_ok=True)
            op.write_bytes(
                gzip.compress(
                    json.dumps(
                        payload, separators=(",", ":"), sort_keys=True, allow_nan=False
                    ).encode("ascii"),
                    mtime=0,
                )
            )
        else:
            with gzip.open(op, "rt", encoding="ascii") as stream:
                previous = json.load(stream)
            compare(previous, payload)
        print(f"{key}    {len(payload['windows'])} windows", flush=True)


def compare(ref, now):
    """Check every discrete field exactly. Tolerate only floating roundoff."""
    if isinstance(ref, float) and isinstance(now, float):
        if abs(ref - now) < 1e-12 * max(abs(ref), 1e-18):
            return
        if ref == now:
            return
    elif isinstance(ref, dict) and isinstance(now, dict) and ref.keys() == now.keys():
        for key in ref:
            compare(ref[key], now[key])
        return
    elif (
        isinstance(ref, list)
        and isinstance(now, (list, tuple))
        and len(ref) == len(now)
    ):
        for a, b in zip(ref, now, strict=True):
            compare(a, b)
        return
    elif type(ref) is type(now) and ref == now:
        return
    raise ValueError("Combination archive differs. Recount before using the results.")


def read(window=None):
    doc = None
    for key in PARTS:
        if window and key != select(window):
            continue
        with gzip.open(OUT / (key + ".json.gz"), "rt", encoding="ascii") as stream:
            part = json.load(stream)
        rows = part.pop("windows")
        if part["format"] != FORMAT or part["source"] != "archive":
            raise ValueError("Invalid case file")
        if doc is None:
            doc = dict(part, windows=[])
        elif dict(part, windows=doc["windows"]) != doc:
            raise ValueError("Inconsistent study settings")
        doc["windows"].extend(
            w for w in rows if window is None or w["window"] == window
        )
    if not doc or not doc["windows"]:
        raise ValueError("Unknown window")
    return doc


def number(x):
    return f"{x:.10g}" if isinstance(x, float) else x if x is not None else ""
