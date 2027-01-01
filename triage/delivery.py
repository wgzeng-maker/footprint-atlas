"""Account for original reuse and which same-base comparisons can still be made."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from .flags import OUT, data, emit, require


def spend(rows, mode):
    grouped = mode == "base"
    full = 128 if mode == "edit" else 192
    extra = 128 if mode == "edit" else 176
    versions = len({r["window"] for r in rows}) + len(rows)
    groups = defaultdict(set)
    for r in rows:
        groups[r["window"], r["site"]].add(r["edit"])
    ordered = sorted(
        rows, key=lambda r: (-r["peak"], -r["mean"], r["window"], r["site"], r["edit"])
    )
    taken = set()
    windows = set()
    for r in ordered:
        selected = groups[r["window"], r["site"]] if grouped else {r["edit"]}
        if selected <= taken:
            continue
        w = windows | {r["window"]}
        k = taken | selected
        if 4 * (16 * versions + extra * (len(w) + len(k))) > 3 * full * versions:
            break
        windows = w
        taken = k
    covered = {k for k, g in groups.items() if len(g) >= 2 and g <= taken}
    return (
        dict(
            baseline=versions * full,
            trial_cost=16 * versions,
            draws=16 * versions + extra * (len(taken) + len(windows)),
            eligible=len(rows),
            edits=len(taken),
            multi=sum(len(g) >= 2 for g in groups.values()),
            multi_kept=len(covered),
            partial=sum(bool(g & taken) and not g <= taken for g in groups.values()),
        ),
        taken,
        covered,
    )


def run(write=False):
    raw = data(OUT / "local_edits.csv.gz")
    flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
    choices = {
        (r["window"], int(r["site"])): r
        for r in data(OUT.parent.parent / "letters/results/positions.csv")
    }
    res = []
    detail = []
    for group in ("R", "W"):
        for label in ("first16", "last16"):
            rows = []
            for d in raw:
                if d["trial"] != label or not d["edit"].startswith(group):
                    continue
                w, t = d["edit"].split("-")
                rows.append(
                    dict(
                        edit=d["edit"],
                        window=w,
                        site=int(t[1:-1]),
                        peak=F(d["peak"]),
                        mean=F(d["mean"]),
                    )
                )
            for mode in ("edit", "control", "base"):
                metrics, selected, covered = spend(rows, mode)
                summary = dict(group=group, trial=label, mode=mode, **metrics)
                for k in ("pair10", "within_bc", "within_cb"):
                    success = {r["edit"] for r in rows if int(flags[r["edit"]][k])}
                    summary[k] = len(success)
                    summary["keep_" + k] = len(selected & success)
                for k in ("nominated", "repeated"):
                    hits = {
                        key
                        for key, r in choices.items()
                        if key[0].startswith(group) and r[k] == "1"
                    }
                    summary[k] = len(hits)
                    summary["keep_" + k] = len(hits & covered)
                res.append(summary)
                if mode == "edit":
                    require(
                        selected
                        == {
                            r["edit"]
                            for r in raw
                            if r["trial"] == label
                            and r["edit"].startswith(group)
                            and r["individual_peak"] == "1"
                        },
                        "Pilot mismatch",
                    )
                for r in rows:
                    detail.append(
                        dict(
                            group=group,
                            trial=label,
                            mode=mode,
                            edit=r["edit"],
                            advanced=int(r["edit"] in selected),
                            multi_kept=int((r["window"], r["site"]) in covered),
                        )
                    )
    emit("delivery.csv", res, write, OUT)
    emit("delivery_edits.csv.gz", detail, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
