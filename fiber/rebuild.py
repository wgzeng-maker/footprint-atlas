"""Reproduce the GM12878 study from public sources or a local cache."""

import argparse
import os
from pathlib import Path
import sys

from sources import cache_root, require, sha

UPSTREAM = {
    "src/smf_net/__init__.py": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "src/smf_net/cnn.py": "61b04afd86b162626be1bcb483a2881559887828a3d84d20a008589c88b97d96",
    "data_preparation/fiberseq/fiberbam_to_calls.py": "f29e3c25c579a19807a2694c9cf43cac43d99aa151371340c75fc5fa48e8e809",
    "data_preparation/fiberseq/calls_io.py": "d578ab9bfe8f33ec6d34a1c9363bb2e1a357499db53e2fa65a34f89c2a6faa7c",
}


def attach(path):
    p = Path(path).resolve()
    for name, digest in UPSTREAM.items():
        require(sha(p / name) == digest, "Unexpected upstream file " + name)
    sys.path.insert(1, str(p / "src"))
    sys.path.insert(1, str(p / "data_preparation" / "fiberseq"))


def main():
    # The resampling calculations use small, repeated matrix products.
    # Use one thread here, as in the benchmark. Other processes are unaffected.
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cache", type=Path, required=True, help="Directory outside the repository"
    )
    ap.add_argument("--smfnet", type=Path, help="Pinned local SMFNet checkout")
    ap.add_argument(
        "--stage",
        choices=["development", "data", "model", "score", "all"],
        default="development",
    )
    args = ap.parse_args()
    d = cache_root(args.cache)
    if args.stage != "score":
        if not args.smfnet:
            ap.error(
                "Provide the pinned --smfnet checkout for extraction or model inference"
            )
        attach(args.smfnet)
    if args.stage in ("development", "data", "all"):
        import cohort
        import extract

        cohort.prepare(d)
        extract.stage(d, True)
        if args.stage != "development":
            extract.stage(d, False)
            cohort.prepare(d, extend=True)
            extract.stage(d, False, holdout=True)
    if args.stage in ("development", "model", "all"):
        import panel

        panel.run(d, True)
        if args.stage != "development":
            import holdout

            panel.run(d, False)
            holdout.infer(d)
    if args.stage in ("all", "score", "development"):
        import benchmark

        dest = d / "aggregate"
        if args.stage == "development":
            benchmark.run(d, d / "development", dev_only=True)
            return
        import observed
        import stability
        import scales
        import triage
        import location
        import holdout
        import regional
        import precision
        import radius
        import patterns
        import compression
        import pool
        import matched
        import targets

        benchmark.run(d, dest)
        observed.run(d, dest)
        stability.run(d, dest)
        scales.run(d, dest)
        triage.run(d, dest)
        location.run(d, dest)
        holdout.run(d, dest)
        regional.run(d, dest)
        precision.run(d, dest)
        radius.run(d, dest)
        patterns.run(d, dest)
        compression.run(d, dest)
        pool.run(d, dest)
        matched.run(d, dest)
        targets.run(d, dest)
        print("Aggregate tables are in the cache under aggregate.")


if __name__ == "__main__":
    main()
