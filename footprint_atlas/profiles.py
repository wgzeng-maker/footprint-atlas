"""Per-position summaries in a named group. Reader uses the standard library."""

FIELDS = ("protected", "called", "can_zero", "can_one", "low", "high")
COLUMNS = ["edit", "source", "state", "position", "zone"]
for version in ("wt", "alt"):
    COLUMNS.append(version + "_definite")
    COLUMNS.extend(version + "_" + name for name in FIELDS)
COLUMNS.extend(["change_low", "change_high"])


def limits(n, counts):
    """Return sharp marginal bounds. The two constructions can use different rows."""
    protected, called, can_zero, can_one = counts
    if n < 5:
        return None, None
    return protected / (n + can_zero), (n + can_one - called + protected) / (
        n + can_one
    )


def rows(record, state=None):
    """Each row compares original and alternative conditional on one group."""
    positions = [s for s in record["sites"] if s["group_grid"]]
    for group in record["map"]["groups"]:
        if state and state != group["state"]:
            continue
        for site, wt, alt in zip(
            positions, group["wt"]["profile"], group["alt"]["profile"], strict=True
        ):
            row = dict(
                edit=record["edit"],
                source=record["source"],
                state=group["state"],
                position=site["position"],
                zone=site["zone"],
            )
            for label, counts in (("wt", wt), ("alt", alt)):
                n = group[label]["definite"]
                row[label + "_definite"] = n
                values = (*counts, *limits(n, counts))
                row.update(
                    (label + "_" + k, v) for k, v in zip(FIELDS, values, strict=True)
                )
            row.update(change_low=None, change_high=None)
            if row["alt_low"] is not None and row["wt_low"] is not None:
                row.update(
                    change_low=row["alt_low"] - row["wt_high"],
                    change_high=row["alt_high"] - row["wt_low"],
                )
            yield row
