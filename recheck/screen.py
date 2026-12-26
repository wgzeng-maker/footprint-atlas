"""Select mouse examples without looking at both the selection and check rows."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from footprint_atlas import data, design, pair_repeat
from patches.tables import emit, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
OUTCOMES = ("none", "few", "direction", "smaller", "repeated", "linked")


def screen():
    cfg = design.Settings()
    for w in data.checked(data.files("archive"), cfg.mode):
        for tag in sorted(w.edits):
            g = design.grid(w, tag, cfg)
            require(not g.blocked, "Changed grid")
            x, y = g.rows(w, tag, slice(192))
            rows, _ = pair_repeat.inspect(
                x, y, g.retained, cfg.pair_points, (5, 16, 32), ("pilot", "pooled")
            )
            for row in rows:
                yield dict(
                    window=w.name,
                    edit=w.key(tag),
                    edits=len(w.edits[tag]),
                    pairs=x.shape[1] * (x.shape[1] - 1) // 2,
                    **{
                        k: ""
                        if v is None
                        else (f"{v:.10f}" if isinstance(v, float) else v)
                        for k, v in row.items()
                    },
                )


def summary(rows, region=False):
    keys = ["edits", "selection", "metric", "minimum"]
    if region:
        keys.insert(0, "window")
    grouped = defaultdict(list)
    for r in rows:
        grouped[tuple(r[k] for k in keys)].append(r)
    for key, z in sorted(grouped.items()):
        counts = Counter(r["outcome"] for r in z)
        require(set(counts) <= set(OUTCOMES), "Unexpected status")
        pooled = sum(
            r["selection"] == "pilot"
            and bool(r["pooled_stage"])
            and r["pilot_delta"] * r["pooled_delta"] > 0
            for r in z
            if r["outcome"] != "none"
        )
        yield dict(
            zip(keys, key, strict=True),
            tested=len(z),
            pairs=sum(r["pairs"] for r in z),
            candidates=sum(r["candidates"] for r in z),
            selected=len(z) - counts["none"],
            signs=sum(counts[k] for k in OUTCOMES[3:]),
            reached=counts["repeated"] + counts["linked"],
            require_edit=sum(
                r["outcome"] == "linked"
                and all(
                    r[t + "_keep"] in ("alternative", "both")
                    for t in (
                        ("second", "third") if r["selection"] == "pilot" else ("pilot",)
                    )
                )
                for r in z
            ),
            require_both=sum(
                r["outcome"] == "linked"
                and all(
                    r[t + "_keep"] == "both"
                    for t in (
                        ("second", "third") if r["selection"] == "pilot" else ("pilot",)
                    )
                )
                for r in z
            ),
            pooled=pooled if key[-3] == "pilot" else "",
            **{name: counts[name] for name in OUTCOMES},
        )


def converted(rows):
    for row in rows:
        yield {
            k: (float(v) if k.endswith("_delta") and v != "" else v)
            for k, v in row.items()
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = list(screen())
    require(len(rows) == 790 * 24, "Incomplete screens")
    emit("edits.csv.gz", rows, args.write, OUT)
    converted_rows = list(converted(rows))
    emit("summary.csv", summary(converted_rows), args.write, OUT)
    emit("windows.csv.gz", summary(converted_rows, True), args.write, OUT)


if __name__ == "__main__":
    main()
