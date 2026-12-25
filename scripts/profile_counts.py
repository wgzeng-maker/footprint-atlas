"""Pure-Python recount from the saved draws for the terminal and release checks."""

import csv
import gzip
from itertools import groupby
from pathlib import Path

from hidden.audit import unpack

BASE = Path(__file__).resolve().parents[1]


def one(panel, edit):
    """Independently label rows 64..191 by counting bits inside the default flanks."""
    window, separator, tag = edit.partition("-")
    if not separator or tag == "WT" or tag not in panel.get(window, {}):
        raise ValueError("Choose an archived edit such as R01-G922T")
    table = panel[window]
    changes = {
        name: [int(z[1:-1]) for z in name.split("+")] for name in table if name != "WT"
    }
    all_changes = sorted(set().union(*changes.values()))
    center = (all_changes[0] + all_changes[-1]) // 2
    sites = []
    left, right, outside = [], [], []
    for pos in table["WT"]:
        zone = (
            "left"
            if center - 192 <= pos < center
            else "right"
            if center <= pos < center + 192
            else "outside"
        )
        include = all(abs(pos - change) > 5 for change in all_changes)
        if include:
            {"left": left, "right": right, "outside": outside}[zone].append(pos)
        sites.append(
            dict(
                position=pos,
                zone=zone,
                group_grid=include,
                group_reason="included" if include else "edit_guard",
                pair_reason="included"
                if all(abs(pos - z) > 5 for z in changes[tag])
                else "edit_guard",
                wt=[(table["WT"][pos] >> 64).bit_count(), 128, 128],
                alt=[(table[tag][pos] >> 64).bit_count(), 128, 128],
            )
        )
    good = min(len(left), len(right), len(outside)) >= 5
    groups = []
    if good:
        masks = {}
        for version in ("WT", tag):
            data = table[version]
            members = dict.fromkeys(("LL", "LH", "HL", "HH"), 0)
            for j in range(64, 192):
                mask = 1 << j
                high = "".join(
                    "H"
                    if 2 * sum(bool(data[i] & mask) for i in side) >= len(side)
                    else "L"
                    for side in (left, right)
                )
                members[high] |= mask
            masks[version] = members
        for state in masks["WT"]:
            group = dict(state=state)
            for key, version in (("wt", "WT"), ("alt", tag)):
                members = masks[version][state]
                n = members.bit_count()
                group[key] = dict(
                    definite=n,
                    profile=[
                        [(table[version][s["position"]] & members).bit_count(), n, 0, 0]
                        for s in sites
                        if s["group_grid"]
                    ],
                )
            groups.append(group)
    return dict(
        edit=edit,
        source="predicted",
        sites=sites,
        start=512,
        stop=1536,
        border=[],
        map=dict(groups=groups, status="complete" if good else "few_flank_sites"),
    )


def verify(path, records):
    """Read the exported CSV, checking every group and all missing-value exclusions."""
    data = unpack()
    total = 0
    with gzip.open(path / "profiles.csv.gz", "rt", encoding="utf-8") as stream:
        blocks = groupby(csv.DictReader(stream), key=lambda r: r["edit"])
        for r in records:
            key = r["edit"]
            original = one(data, key)
            if bool(original["map"]["groups"]) != bool(r["map"]["groups"]):
                raise ValueError("Group availability changed for " + key)
            if not original["map"]["groups"]:
                continue
            name, rows = next(blocks)
            if name != key:
                raise ValueError("Profile order changed for " + key)
            positions = [s for s in original["sites"] if s["group_grid"]]
            for group in original["map"]["groups"]:
                for i, site in enumerate(positions):
                    row = next(rows)
                    total += 1
                    if (row["state"], int(row["position"]), row["zone"]) != (
                        group["state"],
                        site["position"],
                        site["zone"],
                    ):
                        raise ValueError("Profile position changed for " + key)
                    expected = []
                    for label in ("wt", "alt"):
                        n = group[label]["definite"]
                        cnt = group[label]["profile"][i][0]
                        got = [
                            int(row[label + "_" + col])
                            for col in (
                                "definite",
                                "protected",
                                "called",
                                "can_zero",
                                "can_one",
                            )
                        ]
                        if got != [n, cnt, n, 0, 0]:
                            raise ValueError("Profile denominator changed for " + key)
                        if n >= 5:
                            expected.append(cnt / n)
                        for bound in ("low", "high"):
                            cell = row[label + "_" + bound]
                            if (n < 5 and cell) or (
                                n >= 5 and abs(float(cell) - cnt / n) > 1e-12
                            ):
                                raise ValueError("Profile value changed for " + key)
                    for bound in ("low", "high"):
                        cell = row["change_" + bound]
                        if (len(expected) < 2 and cell) or (
                            len(expected) == 2
                            and abs(float(cell) - (expected[1] - expected[0])) > 1e-12
                        ):
                            raise ValueError("Profile change differs for " + key)
            if next(rows, None) is not None:
                raise ValueError("Unexpected group row for " + key)
        if next(blocks, None) is not None:
            raise ValueError("Extra profiles")
    return total
