"""Attach the historical lead and upstream substitutions to public window IDs.

The optional source check reads original selection manifests locally and
compares a fixed projection to design.csv. Replay only needs that projection.
"""

import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path
import re
from footprint_atlas import data
from footprint_atlas.core import check
from activation.tables import table

HERE = Path(__file__).resolve().parent
MAP = HERE.parent / "support/provenance/recount.csv"
MANIFESTS = {
    "central/selected.csv": "7bf101001d781ad64ae331acd5e10f125ce03fd09094e7a4df08ef454a99cbc3",
    "paired/selected.csv": "1a0366e4b3a681b2f1ed5a169015b75dd318d02fa940e31a3f1412df261e5ec4",
    "design.csv": "590c46a2b5a12c3d06bb0228b29433b21d136f69658b18fff84aefca2e885e61",
}
PANELS = {"C": "central", "P": "paired"}
ROLES = ("A", "outside", "B")


def read(path, digest=None):
    content = path.read_bytes()
    if digest:
        check(hashlib.sha256(content).hexdigest() == digest, "Assignment input changed")
    return list(csv.DictReader(content.decode("ascii").splitlines()))


def assignments():
    return read(MAP, "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf")


def extract(folder):
    raw = {k: read(folder / k, v) for k, v in MANIFESTS.items()}
    lookup = {r["region"]: r["window"] for r in assignments()}
    manifest = {(r["region"], r["side"]): r for r in raw["design.csv"]}
    for panel in PANELS.values():
        for r in raw[panel + "/selected.csv"]:
            points = [int(r[k]) for k in "luvh"]
            flags = {}
            for tag in ROLES:
                if r[tag]:
                    treatment = manifest.pop((r["id"], tag))
                    check(r[tag] == treatment["edit"], "Edit mismatch")
                    flags[tag] = treatment["context_changed"] == "True"
            check(manifest.pop((r["id"], "WT"))["edit"] == "WT", "Missing WT")
            yield dict(
                panel=panel,
                design=r["id"],
                window=lookup[r["region"]],
                motif=r["ma"],
                start=r["start"],
                bits=r["bits"],
                **{k: r[k] for k in ("A", "loss_A", "outside")},
                second=r["mb"] if r["B"] else "",
                **{k: r[k] for k in ("start_b", "bits_b", "B", "loss_B")},
                targets="|".join(map(str, points)),
                context_changed=int(flags["A"] or flags["outside"]),
            )
    check(not manifest, "Unexpected assignments")


def load():
    rows = read(HERE / "design.csv")
    check(
        len(rows) == 117 and len({r["design"] for r in rows}) == 117, "Historical panel"
    )
    panel = {w.name: w for w in data.files("archive")}
    central, paired = (
        {r["window"] for r in rows if r["panel"] == p} for p in PANELS.values()
    )
    check(
        (len(central), len(paired), len(central & paired)) == (68, 49, 25),
        "Panel sizes",
    )
    ct = Counter()
    for r in rows:
        w = panel[r["window"]]
        check(
            w.name.startswith("W") and PANELS[r["design"][0]] == r["panel"], "Design ID"
        )
        points = list(map(int, r["targets"].split("|")))
        check(
            len(set(points)) == 4
            and sorted(points) == points
            and set(points) <= set(w.positions["WT"]),
            "Original readouts",
        )
        a, o, b = [r[k] for k in ROLES]
        for t in (a, o, b):
            if t:
                check(
                    re.fullmatch(r"[ACGT]\d+[ACGT]", t)
                    and w.edits[t] == (int(t[1:-1]),),
                    "Unrecognized substitution",
                )
        pa, po = w.edits[a][0], w.edits[o][0]
        start = int(r["start"])
        check(
            (a[0], a[-1]) == (o[0], o[-1])
            and 41 <= start - po <= 100
            and start <= pa < start + 25
            and float(r["loss_A"]) > 0,
            "Lead and upstream edits",
        )
        if r["panel"] == "central":
            check(
                r["motif"] in ("CTCF+", "CTCF-") and not b and not r["second"],
                "Central design",
            )
        else:
            check(
                r["second"]
                and start < int(r["start_b"]) <= w.edits[b][0] < int(r["start_b"]) + 25
                and float(r["loss_B"]) > 0,
                "Paired design",
            )
        altered = any(abs(q - p) <= 1 for p in points for q in (pa, po))
        check(r["context_changed"] == str(int(altered)), "Readout guard")
        ct[r["panel"]] += int(not altered)
    check(ct == dict(central=61, paired=40), "Readout guard count")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, help="Original selection manifests, optional"
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="With --source, build the local assignment table",
    )
    args = parser.parse_args()
    if args.write and not args.source:
        parser.error("Writing requires the original manifests")
    if args.source:
        table("design", list(extract(args.source)), args.write, directory=HERE)
    rows = load()
    print(
        len(rows),
        "assigned designs in",
        len({r["window"] for r in rows}),
        "original windows",
    )


if __name__ == "__main__":
    main()
