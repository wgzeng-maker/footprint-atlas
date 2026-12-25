"""Fetch the independent set of chromosomes using the original Fiber-seq code."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "fiber"))

from cohort import CHROM, select_candidates  # noqa: E402
from extract import stage_selected  # noqa: E402
from rebuild import attach  # noqa: E402
from sources import cache_root, local_write, require  # noqa: E402

FRESH = {f"chr{i}": None for i in range(1, 23) if f"chr{i}" not in CHROM}


def select(directory):
    chosen, held = select_candidates(directory, FRESH)
    require(not held and chosen, "Unexpected selection")
    path = directory / "fresh.json"
    if path.exists():
        require(json.loads(path.read_text()) == chosen, "Different prior selection")
    else:
        local_write(path, json.dumps(chosen).encode())
    print(len(chosen), "regions in the fresh panel", flush=True)
    return chosen


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--smfnet", type=Path, help="Local upstream checkout for decoding")
    ap.add_argument("--select-only", action="store_true")
    args = ap.parse_args()
    if not args.select_only and not args.smfnet:
        ap.error("Extraction requires the upstream decoder via --smfnet")
    d = cache_root(args.cache)
    chosen = select(d)
    if not args.select_only:
        attach(args.smfnet)
        stage_selected(d, chosen)


if __name__ == "__main__":
    main()
