"""Exact saved-archive recall, coverage and cost under complete position follow-up."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import ceil
from .design import SCORES, DEPTH
from .flags import ENDPOINTS


def fmt(x):
    return str(x) if int(x) == x else f"{float(x):.6f}"


def depth(method):
    return DEPTH[method.split("_")[1]][1] if "_" in method else 0


def method_list(cohort):
    return ["random"] + [
        m for m in SCORES if cohort == "R" or m.startswith("all_") or m == "motif"
    ]


def position_data(rows, bases, flags):
    out = defaultdict(dict)
    for r in bases:
        out[r["window"]][r["offset"]] = [r, Counter()]
    for r in rows:
        stats = out[r["window"]][r["offset"]][1]
        stats["edits"] += 1
        stats["siblings"] += 1 - r["first"]
        for k in ENDPOINTS:
            if int(flags[r["edit"]][k]):
                stats[k] += 1
                stats["sib_" + k] += 1 - r["first"]
                stats["base_" + k] = 1
    return out


def counts(panel, method, quarter):
    n = len(panel)
    k = ceil(n * quarter / 4)
    all_counts = Counter()
    taken = Counter()
    for r, c in panel.values():
        chance = F(k, n) if method == "random" else int(r[method] <= k)
        all_counts.update(c)
        taken.update({key: chance * v for key, v in c.items()})
    all_counts.update(windows=1, positions=n, baseline=128 * (1 + all_counts["edits"]))
    take_all = method.startswith("all_")
    cost_pilot = (1 + (all_counts["edits"] if take_all else n)) * depth(method)
    taken.update(positions=k, pilot=cost_pilot, follow=128 * (1 + taken["edits"]))
    return all_counts, taken


def row(group, omitted, method, quarter, total, keep):
    record = dict(
        group=group,
        omitted=omitted,
        method=method,
        quarter=quarter,
        windows=total["windows"],
    )
    for m in (
        "positions",
        "edits",
        "siblings",
        *(key for k in ENDPOINTS for key in (k, "base_" + k, "sib_" + k)),
    ):
        record[m] = total[m]
        record["keep_" + m] = fmt(keep[m])
    bill = keep["pilot"] + keep["follow"]
    record.update(
        pilot=keep["pilot"],
        follow=fmt(keep["follow"]),
        draws=fmt(bill),
        baseline=total["baseline"],
        saving_pct=fmt(100 * (1 - bill / total["baseline"])),
    )

    def meets(name):
        return total[name] > 0 and 10 * keep[name] >= 9 * total[name]

    record["clears"] = (
        int(
            all(map(meets, ("pair10", "sib_pair10", "within_bc", "within_cb")))
            and 4 * bill <= 3 * total["baseline"]
        )
        if group == "R" and method != "random"
        else ""
    )
    return record


def summary(groups):
    for cohort in ("R", "W"):
        names = sorted(w for w in groups if w.startswith(cohort))
        for method in method_list(cohort):
            for quarter in (1, 2, 3, 4):
                parts = {w: counts(groups[w], method, quarter) for w in names}
                drops = [""]
                if (
                    cohort == "R"
                    and method in ("loss_first16", "all_first16")
                    and quarter == 2
                ):
                    drops += names
                for drop in drops:
                    total, keep = Counter(), Counter()
                    for w, (a, b) in parts.items():
                        if w != drop:
                            total.update(a)
                            keep.update(b)
                    yield row(cohort, drop, method, quarter, total, keep)
