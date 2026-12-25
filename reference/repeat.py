"""Check the same label sets on all saved supplemental predictions."""

import argparse
from run import DEFAULT, FOLDER, encode
from reference.flow import unmatched
from footprint_atlas import data, reference
from footprint_atlas.core import check, load
from footprint_atlas.compatibility import can_enter, forced_in, names, MASKS
from hidden.saved import tails


def calculate():
    inventory = tails(load())
    blocks = data.checked(data.files("archive"), "predicted")
    rows = []
    for w in blocks:
        for tag in sorted(w.edits):
            if (w.name, tag) not in inventory:
                continue
            extra = inventory[w.name, tag]
            for scope in ("all", "bracketed"):
                sub = scope == "bracketed"
                initial = reference.stress(w, tag, DEFAULT, spanning=sub)
                hold = reference.stress(
                    w, tag, DEFAULT, spanning=sub, supplemental=extra
                )
                check((initial is None) == (hold is None), "Eligibility changed")
                row = dict(
                    window=w.name,
                    edit=w.key(tag),
                    masks=scope,
                    rows=len(extra[0]),
                    status="unresolved",
                )
                rows.append(row)
                if initial is None:
                    continue
                check(
                    hold["numerator"] == unmatched(hold["alt"], hold["wt"]),
                    "Flow disagreement",
                )
                keep = initial["numerator"] * 10 >= initial["denominator"]
                any_set = hold["numerator"] * 10 >= hold["denominator"]
                row.update(
                    status="available",
                    initial=initial["low"],
                    kept=keep,
                    extra_complete=hold["complete"],
                    extra_min=hold["low"],
                    extra_max=hold["high"],
                    extra_any=any_set,
                )
                if keep:
                    s = next(s for s in MASKS if names(s) == initial["witness"])
                    size = len(extra[0]) * hold["masks"]
                    lo = forced_in(hold["alt"], s) - can_enter(hold["wt"], s)
                    high = can_enter(hold["alt"], s) - forced_in(hold["wt"], s)
                    check(lo * size <= hold["numerator"], "Fixed cut exceeds best")
                    row.update(
                        fixed=names(s),
                        minimum=lo,
                        denominator=size,
                        fixed_min=lo / size,
                        fixed_max=high / size,
                        repeated=10 * lo >= size,
                    )
    check(len(rows) == 204, "Additional archive incomplete")
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    rows = calculate()
    path = FOLDER / "repeat.csv"
    if a.write:
        path.write_bytes(encode(rows))
    check(encode(rows) == path.read_bytes(), "Further predictions changed")
    for k in ("all", "bracketed"):
        ok = [r for r in rows if r["masks"] == k and r["status"] == "available"]
        sel = [r for r in ok if r["kept"]]
        print(
            k,
            len(ok),
            "available,",
            len(sel),
            "selected,",
            sum(r["repeated"] for r in sel),
            "same contrast repeated.",
        )
