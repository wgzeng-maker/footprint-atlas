"""Rebuild the frozen decisions from the original archive and the additional rows."""

import argparse
from footprint_atlas import (
    combination_forecast as forecast,
    combination_scan as scan,
    data,
)
from .tables import save


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    blocks = data.checked(data.files("archive"), "predicted")
    doc = scan.screen(blocks, "archive")
    forecast.attach(scan.annotate(doc), blocks)
    save(doc, args.write)


if __name__ == "__main__":
    main()
