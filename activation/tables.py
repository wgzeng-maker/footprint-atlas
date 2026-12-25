"""Plain text output with deterministic order and tolerant numeric replay."""

import csv
import io
import math
from pathlib import Path
from .extract import require

RESULTS = Path(__file__).resolve().with_name("results")


def format_cell(value):
    if isinstance(value, float):
        require(math.isfinite(value), "Non-finite output")
        return f"{value:.10f}"
    return "" if value is None else str(value)


def encode(rows):
    dst = io.StringIO(newline="")
    fields = list(rows[0])
    w = csv.DictWriter(dst, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    for r in rows:
        require(r.keys() == rows[0].keys(), "Inconsistent output columns")
        w.writerow({k: format_cell(v) for k, v in r.items()})
    return dst.getvalue()


def table(stem, rows, write=False, directory=RESULTS):
    """Exact match for labels and integer counts, tolerance for solver outputs."""
    path = directory / f"{stem}.csv"
    text = encode(rows)
    if write:
        directory.mkdir(exist_ok=True)
        path.write_text(text, encoding="ascii", newline="")
        return
    with path.open(encoding="ascii", newline="") as stream:
        saved = csv.DictReader(stream)
        require(saved.fieldnames == list(rows[0]), f"{stem} columns")
        for line, (given, wanted) in enumerate(zip(saved, rows, strict=True), 2):
            require(given.keys() == wanted.keys(), f"{stem} row width")
            for k, v in wanted.items():
                if isinstance(v, float):
                    ok = math.isclose(float(given[k]), v, rel_tol=1e-6, abs_tol=1e-7)
                else:
                    ok = given[k] == format_cell(v)
                require(ok, f"{stem}, line {line}, field {k}")
