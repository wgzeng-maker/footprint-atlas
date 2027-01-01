"""Compare frozen displays across cutoffs on the same two additional halves."""

import argparse
from collections import defaultdict
from .study import OUT
from triage.flags import OUT as ORIGINAL, data, emit, require


def score(r):
    """Exact signed numerator in units of one observation per half."""
    if not int(r["eligible"]):
        return 0
    a, b = int(r["half1"]), int(r["half2"])
    if a < 0 and b < 0:
        return max(a, b)
    if a > 0 and b > 0:
        return min(a, b)
    return 0


def counts(rows, passed):
    group = defaultdict(lambda: {"display": set(), "totals": set()})
    for r in rows:
        if r["method"] not in ("display", "totals"):
            continue
        v = score(r)
        n = int(r["n"])
        require(
            n % 2 == 0 and int(r["both"]) == int(abs(v) * 20 >= n),
            "Half score mismatch",
        )
        sign = (v > 0) - (v < 0)
        key = (r["edit"], r["left"], r["right"])
        for cutoff in (5, 10, 15, 20):
            for strict in (0, 1):
                chosen = group[cutoff, strict, r["window"], r["edit"]][r["method"]]
                if abs(v) * 200 >= n * cutoff and (
                    not strict or passed.get(key) == sign
                ):
                    chosen.add(sign)
    for (cutoff, strict, window, edit), s in sorted(group.items()):
        yield dict(
            cutoff=cutoff,
            search_required=strict,
            window=window,
            edit=edit,
            **{
                method: "".join(
                    letter for sign, letter in ((1, "U"), (-1, "D")) if sign in signs
                )
                for method, signs in s.items()
            },
        )


def summarize(cases):
    for cutoff in (5, 10, 15, 20):
        for strict in (0, 1):
            current = [
                r
                for r in cases
                if (r["cutoff"], r["search_required"]) == (cutoff, strict)
            ]
            for region in ["all"] + sorted({r["window"] for r in current}):
                sample = [
                    r for r in current if region == "all" or r["window"] == region
                ]
                for by in (0, 1):
                    a, b = (
                        {(r["edit"], x if by else "") for r in sample for x in r[k]}
                        for k in ("display", "totals")
                    )
                    yield dict(
                        cutoff=cutoff,
                        search_required=strict,
                        window=region,
                        edits=len(sample),
                        unit="direction" if by else "edit",
                        display=len(a),
                        totals=len(b),
                        shared=len(a & b),
                        display_only=len(a - b),
                        totals_only=len(b - a),
                        union=len(a | b),
                    )


def run(write=False):
    pairs = {
        (r["edit"], r["left"], r["right"]): 1 if int(r["b"]) > 0 else -1
        for r in data(ORIGINAL / "pairs.csv.gz")
    }
    require(len(pairs) == 13357, "Unexpected search size")
    rows = list(counts(data(OUT / "list_extras.csv.gz"), pairs))
    results = list(summarize(rows))
    require(len(rows) == 8 * 82, "Unexpected follow-up inventory")
    require(
        [
            tuple(r[k] for k in ("display", "totals", "shared"))
            for r in results
            if r["window"] == "all" and r["cutoff"] == 10 and not r["search_required"]
        ]
        == [(21, 25, 20), (31, 31, 19)],
        "Primary comparison differs",
    )
    emit("list_directions.csv", rows, write, OUT)
    emit("list_comparison.csv", results, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
