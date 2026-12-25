"""Verify archived pair, association and pattern analyses. Full replay needs NumPy."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import gzip
from hashlib import sha256
from math import isclose

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
LEDGER = ROOT / "contents.sha256"


def raw(path):
    return (
        gzip.decompress(path.read_bytes())
        if path.suffix == ".gz"
        else path.read_bytes()
    )


def inventory():
    inputs = ROOT.parent / "visibility" / "inputs"
    items = [
        inputs / name
        for name in ["dual_sites.csv.gz", "dual_fragments.csv.gz", "pilot.csv.gz"]
    ]
    items += sorted(RESULTS.glob("*.csv*"))
    return "".join(
        f"{sha256(raw(f)).hexdigest()}  {f.relative_to(ROOT.parent)}\n" for f in items
    )


def check(good, why):
    if not good:
        raise ValueError(why)


def replay():
    import screen
    import coordination
    import arrangement
    import challenge
    import beyond

    with TemporaryDirectory() as folder:
        dest = Path(folder)
        for module in (screen, coordination, arrangement, challenge, beyond):
            module.analyze(dest)
        check(
            sorted(x.name for x in dest.iterdir())
            == sorted(x.name for x in RESULTS.glob("*.csv*")),
            "Incomplete output",
        )
        for actual in dest.iterdir():
            saved = RESULTS / actual.name
            if raw(actual) == raw(saved):
                continue
            check(
                actual.name.startswith(("challenge", "shape", "beyond", "lengths")),
                "Different exact result " + actual.name,
            )
            # Permit harmless differences at the last reported decimal after
            # changing the CPU or BLAS. Require integers and text exactly.
            with actual.open() as a, saved.open() as b:
                for x, y in zip(csv.reader(a), csv.reader(b), strict=True):
                    for u, v in zip(x, y, strict=True):
                        if u != v:
                            check(
                                "." in u
                                and "." in v
                                and isclose(
                                    float(u), float(v), rel_tol=1e-12, abs_tol=1.1e-8
                                ),
                                "Numerical difference in " + actual.name,
                            )
    print("All mouse analyses regenerated in a temporary directory.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--crosscheck", action="store_true")
    ap.add_argument("--replay", action="store_true")
    args = ap.parse_args()
    check(
        LEDGER.read_text() == inventory(),
        "Unexpected input or result. Digests are over uncompressed bytes.",
    )
    print("Mouse inputs and outputs match the archived checksums.")
    if args.crosscheck:
        import verify_pairs
        import verify_patterns

        verify_pairs.check()
        verify_patterns.check()
    if args.replay:
        replay()


if __name__ == "__main__":
    main()
