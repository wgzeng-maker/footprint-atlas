"""Check the evidence or replay the frozen analysis. Offline unless --fetch is used."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HOME = Path(__file__).resolve().parent
DATA = HOME / "inputs"
OUT = HOME / "results"
GROUPS = ("active", "background")
STEPS = (
    "benchmark",
    "summaries",
    "followup",
    "visible",
    "gaps",
    "tally",
    "one_site",
    "deletion_controls",
    "boundaries",
    "whole_read",
)


def verify(path, relative_to):
    count = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        want, name = line.split("  ", 1)
        file = relative_to / name
        if hashlib.sha256(file.read_bytes()).hexdigest() != want:
            raise ValueError("Different archived content in " + name)
        count += 1
    return count


def audit():
    verify(HOME / "dependencies.sha256", HOME.parent)
    verify(HOME / "references.sha256", HOME.parent)
    verify(HOME / "freeze.sha256", HOME)
    n = verify(HOME / "release.sha256", HOME)
    print(
        f"Verified {n} archived files, frozen active analysis and pinned dependencies.", flush=True
    )


def compare(expected, new):
    if expected.read_bytes() == new.read_bytes():
        return True
    if expected.suffix == ".gz":
        if gzip.decompress(expected.read_bytes()) == gzip.decompress(new.read_bytes()):
            return False
    raise ValueError("Replay differs in " + expected.name)


def job(command, *args):
    env = dict(os.environ)
    env.update(
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    subprocess.run(
        [sys.executable, str(HOME / (command + ".py")), *map(str, args)],
        check=True,
        cwd=HOME,
        env=env,
    )


def replay(out, workers=2):
    print(
        "Rebuilding all result files on CPU. The supplied reads and model samples stay fixed.",
        flush=True,
    )

    def worker(group):
        for step in STEPS:
            job(step, group, "--out", out)

    def final(group):
        job("geometry", group, "--out", out)

    def edit():
        job("edit_check", "--out", out)
        job("witness", "--out", out)
        job("site_loss", "--out", out)

    # Spend the shorter group's spare time on the model audit. Only the
    # constant baseline for the geometry check needs the other group.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        work = [pool.submit(worker, name) for name in GROUPS]
        work.append(pool.submit(edit))
        for task in work:
            task.result()
        list(pool.map(final, GROUPS))
    names = sorted(p.name for p in OUT.iterdir() if p.is_file() and not p.name.startswith("."))
    if set(names) != {p.name for p in out.iterdir()}:
        raise ValueError("Different result inventory")
    matches = sum(compare(OUT / name, out / name) for name in names)
    print(
        f"Reproduced {len(names)} files. {matches} byte-identical, {len(names) - matches} matched after decompression."
    )


def source(folder, fetch):
    specs = ("ONT_mESC_acRegions.h5", "ONT_mESC_bgRegions.h5", "demo.fa", "regions.tsv")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        flags = ["--fetch"] if fetch else []
        if folder:
            for flag, name in zip(("active", "background", "fasta", "mapping"), specs, strict=True):
                if (folder / name).is_file():
                    flags.extend(["--" + flag, (folder / name).resolve()])
        for group in GROUPS:
            job("records", group, *flags, "--out", root)
            for ext in (".bin.gz", ".csv"):
                compare(DATA / (group + ext), root / (group + ext))
    print("Verified original source digests, crop, grid, exclusions and both packed datasets.")


def networks():
    """Verify the additional denominator study separately from the main replay."""
    expected = HOME / "exports"
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "exports"
        job("branches", "--out", folder)
        job("branch_check", "--verify-scan", "--out", folder / "checks.csv")
        files = ("links.csv.gz", "summary.csv", "checks.csv")
        if sorted(p.name for p in folder.iterdir()) != sorted(files):
            raise ValueError("Unexpected network files")
        matched = sum(compare(expected / file, folder / file) for file in files)
        print(f"Reproduced 3 network exports. {matched} byte-identical. All pair counts checked.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--replay", action="store_true", help="Regenerate the 63 main result files for comparison"
    )
    cli.add_argument(
        "--networks", action="store_true", help="Rebuild network exports and verify all counts"
    )
    cli.add_argument("--workers", type=int, choices=(1, 2), default=2)
    cli.add_argument("--out", type=Path, help="Keep regenerated files in a new directory")
    cli.add_argument(
        "--source", type=Path, help="Rebuild inputs using local demo files with their public names"
    )
    cli.add_argument(
        "--fetch",
        action="store_true",
        help="Allow download of missing public demo files for the source check",
    )
    args = cli.parse_args()
    audit()
    if args.source or args.fetch:
        source(args.source, args.fetch)
    if args.networks:
        networks()
    if args.out:
        path = args.out.resolve()
        if path.is_relative_to(OUT) or path.is_relative_to(DATA):
            cli.error("Choose a new directory outside the supplied inputs and results")
        path.mkdir()
        replay(path, args.workers)
    elif args.replay:
        with tempfile.TemporaryDirectory() as tmp:
            replay(Path(tmp), args.workers)


if __name__ == "__main__":
    main()
