"""Verify the public GEO inputs, then refit the exploratory all-position analyses.

Run the smaller motif fits separately with 'make reporters'. The expensive
step here uses each full matrix once per counting mode for all three models.
No individual calls are written to the project.
"""

import argparse
import csv
import hashlib
from pathlib import Path

from activation.tables import table
from . import allpairs, gaps, wide
from .source import MODES, ROOT, REF, REF_SHA, SOURCE, REGIONS, require, get_bytes


def resources():
    links = {REF: REF_SHA}
    for name in ("manifest.csv", "methylation_files.csv"):
        with (ROOT / name).open(encoding="ascii", newline="") as f:
            for row in csv.DictReader(f):
                url = row["url"]
                require(
                    url.startswith(f"{SOURCE}/{row['gsm']}/suppl/")
                    and url.endswith(".gz")
                    and url not in links,
                    "Unexpected GEO file",
                )
                links[url] = row["sha256"]
    require(len(links) == 97, "Expected a reference, 64 matrices and 32 count files")
    return links


def check_inputs(directory, download=False):
    if download:
        directory.mkdir(parents=True, exist_ok=True)
    for url, digest in resources().items():
        name = url.rsplit("/", 1)[-1]
        path = directory / name
        if not path.is_file() and download:
            data = get_bytes(None, url)
            require(
                hashlib.sha256(data).hexdigest() == digest, "Changed download " + name
            )
            with path.open("xb") as f:
                f.write(data)
            print("Saved", name, flush=True)
        with path.open("rb") as f:
            require(
                hashlib.file_digest(f, "sha256").hexdigest() == digest,
                "Checksum " + name,
            )
    print("All 97 GEO file checksums verified.", flush=True)


def refit(directory, mode):
    rows = []
    for assay in REGIONS:
        data = wide.read_files(directory, mode, assay)
        if assay == "reporter":
            table(
                f"gaps_{mode}", gaps.analysis(*data, mode), directory=ROOT / "results"
            )
            print(mode, "gap contrasts verified.", flush=True)
            table(f"wide_{mode}", wide.audit(*data, mode), directory=ROOT / "results")
            print(mode, "wider baselines verified.", flush=True)
        rows.extend(allpairs.audit(*data, mode, assay))
        del data
    table(f"all_pairs_{mode}", rows, directory=ROOT / "results")
    print(mode, "all reporter and control pairs verified.", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--directory", type=Path, required=True, help="Folder for all 97 GEO files."
    )
    p.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing files. Existing files are never overwritten.",
    )
    p.add_argument(
        "--inputs-only", action="store_true", help="Stop after verifying the checksums."
    )
    p.add_argument(
        "--mode", choices=MODES, help="Run one counting mode. Default runs both."
    )
    args = p.parse_args()
    check_inputs(args.directory, args.download)
    if not args.inputs_only:
        for mode in (args.mode,) if args.mode else MODES:
            refit(args.directory, mode)


if __name__ == "__main__":
    main()
