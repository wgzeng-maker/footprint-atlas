"""How much can the existing unedited molecules say about the 21 selected pairs?"""

from collections import defaultdict
import numpy as np
from records_io import INPUT, OUTPUT, read_csv, check, write_csv
from long_reads import DATA, read
from readout import scan


def analyze(out, inputs=INPUT):
    pairs = defaultdict(list)
    for r in read_csv(out / "selected.csv"):
        if r["mode"] == "recorded":
            key = (r["window"], int(r["left"]), int(r["right"]))
            pairs[key].append(r)
    regions = {r["window"]: r["region"] for r in read_csv(inputs / "screen.csv.gz")}
    needed = {regions[k[0]] for k in pairs}
    windows = {w.key: w for w in read(DATA / "active.bin.gz") if w.key in needed}
    check(len(windows) == len(needed) == 14 and len(pairs) == 21, "Unknown selection")
    stats = []
    for (window, left, right), links in sorted(pairs.items()):
        w = windows[regions[window]]
        i, j = np.searchsorted(w.p, (left, right))
        pair = (left, right)
        check((w.p[i], w.p[j]) == pair, "Unknown endpoints")
        (full,) = scan(w.x, w.p, pair=pair)
        observed = w.x[(w.x[:, i] >= 0) & (w.x[:, j] >= 0)]
        (ends,) = scan(observed, w.p, pair=pair)
        for name, r in (("all", full), ("observed_ends", ends)):
            stats.append(
                (
                    window,
                    left,
                    right,
                    w.key,
                    w.info["source_split"],
                    len(links),
                    name,
                    *(
                        r[k]
                        for k in (
                            "rows",
                            "continuous_coverage",
                            "same_min",
                            "same_max",
                            "split_min",
                            "split_max",
                            "both_min",
                            "both_max",
                            "low",
                            "high",
                            "may_be_empty",
                        )
                    ),
                )
            )
    write_csv(
        out / "baseline.csv",
        "window left right region split links sample n complete joined_low joined_high "
        "split_low split_high both_low both_high within_low within_high may_be_empty",
        stats,
    )


if __name__ == "__main__":
    analyze(OUTPUT)
