"""Build a deterministic, offline archive of the verified reliability analysis."""

from __future__ import annotations

import argparse
import io
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from run import HOME, audit

NAME = "footprint-reliability"
ROOT = HOME.parent
GUIDE = """Footprint Atlas    |    Does this link depend on one reading?

Open a terminal in this extracted folder. Start with

    python3 reliability/view.py example
    python3 reliability/view.py network --window W13
    python3 reliability/view.py edit R06 G1299T
    python3 reliability/view.py loss R06 G1299T
    python3 reliability/run.py

These commands use only the Python standard library. See reliability/README.md
for instructions on scanning, testing and replay. The complete reliability
workflow runs offline. Python 3.12 and NumPy 2.3.5 were used for the analysis.
h5py is optional for HDF5 sources. The other folders include dependencies,
licenses and historical context. Replay starts from the included measurement grids
and saved model draws. See reliability/DATA.md for provenance and limitations.

"""


def listed(name, base):
    for line in (HOME / name).read_text(encoding="utf8").splitlines():
        _, file = line.split("  ", 1)
        resolved = (base / file).resolve()
        if not resolved.is_relative_to(base) or not resolved.is_file():
            raise ValueError("Unsafe or missing archive entry " + file)
        yield resolved


def inventory():
    files = set(listed("release.sha256", HOME))
    expected = {
        path
        for path in HOME.iterdir()
        if path.is_file()
        and path.suffix in (".py", ".txt", ".tsv", ".md", ".sha256")
        and path.name != "release.sha256"
    }
    for folder in ("inputs", "results", "exports"):
        expected.update(
            p for p in (HOME / folder).iterdir() if p.is_file() and not p.name.startswith(".")
        )
    if files != expected:
        raise ValueError(f"Release inventory mismatch {files ^ expected}")
    files.add(HOME / "release.sha256")
    for name in ("dependencies.sha256", "references.sha256"):
        files.update(listed(name, ROOT))
    return sorted(files)


def build():
    audit()
    output = io.BytesIO()
    files = inventory()
    with ZipFile(output, "w") as z:

        def write(name, data):
            info = ZipInfo(f"{NAME}/{name}", date_time=(2026, 12, 25, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=6)

        write("START-HERE.txt", GUIDE.encode("utf8") + (HOME / "brief.txt").read_bytes())
        for path in files:
            write(path.relative_to(ROOT).as_posix(), path.read_bytes())
    return output.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path, help="New ZIP file")
    a = parser.parse_args()
    data = build()
    with a.target.open("xb") as f:
        f.write(data)
    print(sha256(data).hexdigest(), a.target)
