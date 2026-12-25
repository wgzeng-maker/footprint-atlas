"""Optional audit of reporter geometry and expression endpoint coverage."""

import argparse
from collections import Counter
import csv
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import openpyxl

from .extract import SHA, member, require
from .tables import table


def inspect(arc):
    def sheet(i, name):
        with member(arc, f"Table {i}.xlsx") as sub:
            workbook = openpyxl.load_workbook(
                io.BytesIO(sub.read()), data_only=True, read_only=True
            )
            records = list(workbook[name].values)
            workbook.close()
            return records[1:]

    info = sheet(1, "TetO library")
    require(len(info) == 29, "Expected three reporter families")
    # Detect the repeat period from recurring 19-base substrings. No
    # probe sequence or molecule-level information goes into the inventory.
    for _, n, spacing, bg, seq in info:
        require(spacing == (21 if bg == 0 else 18), "Reporter geometry")
        if n >= 2:
            seq = seq.upper()
            mer, hits = Counter(
                seq[j : j + 19] for j in range(len(seq) - 18)
            ).most_common(1)[0]
            starts = [j for j in range(len(seq) - 18) if seq[j : j + 19] == mer]
            require(
                hits == n
                and all(b - a == spacing + 19 for a, b in zip(starts, starts[1:])),
                "Repeat period",
            )
    with io.TextIOWrapper(member(arc, "Table 5.csv"), encoding="utf-8") as f:
        protein = Counter(
            (int(row["time"]), int(row["background"]), int(row["TFBS"]))
            for row in csv.DictReader(f)
            if row["dox"] == "1000"
            and not row["drug"]
            and row["time"] in ("2", "8", "24")
            and row["MFI_TO_USE"]
        )
    rna = Counter(
        (int(r[4]), int(r[1][:-1]))
        for r in sheet(6, "Sheet1")
        if r[0] == "Dox Timecourse"
        and r[1].endswith("x")
        and r[4] in (2, 8, 24)
        and not r[5]
        and r[-1] is not None
    )
    out = []
    for t in (2, 8, 24):
        for _, n, spacing, bg, _ in info:
            if 2 <= n <= 8:
                out.append(
                    dict(
                        hour=t,
                        bg=bg,
                        sites=n,
                        table1_spacing_bp=spacing,
                        period_bp=spacing + 19,
                        flow_rows=protein[t, bg, n],
                        rna_rows_one_series_by_count=rna[t, n] if bg == 0 else None,
                    )
                )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    with args.archive.open("rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() == SHA, "Archive checksum")
    with ZipFile(args.archive) as arc:
        rows = inspect(arc)
    table("inventory", rows, args.write)
    print("Checked reporter periods and expression coverage at 2, 8 and 24 hours.")


if __name__ == "__main__":
    main()
