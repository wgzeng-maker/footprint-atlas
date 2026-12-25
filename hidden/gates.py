"""Post-screen diagnostics for the cheap decision before deeper sampling."""

import numpy as np

from pairs import scan

LEVELS = (10, 15, 20)


def repeat(q, r, points):
    """Same pair and sign. Both partitions must individually meet the size cutoff."""
    return (
        (q.same * r.same > 0)
        & (100 * np.abs(q.same) >= points * q.n)
        & (100 * np.abs(r.same) >= points * r.n)
    )


def choice(a, b, check):
    # Select the largest replicated shift in the two halves of 65–192. Neither
    # the pilot filtering decision nor later available draws are used to rank.
    strength = np.where(a.same * b.same > 0, np.minimum(abs(a.same), abs(b.same)), 0)
    best = np.flatnonzero(strength == strength.max())
    k = int(best[np.argmax(abs(check.same[best]))])
    return k


def gate(edit, p, q, tail, clf):
    pilot, a, b, check, _ = q
    row = dict(
        edit=edit, keep_mean=int(not pilot.small_mean), keep_sites=int(not pilot.quiet)
    )
    extra = None if tail is None else scan(*tail, pilot.ij)
    if extra is not None:
        for label, strict in (("two", False), ("whole", True)):
            left, right = check.hits(strict), extra.hits(strict)
            row[label + "_extra"] = int(np.count_nonzero(right))
            row[label + "_extra_repeat"] = int(np.sum((right != 0) & (left == right)))
        row.update(extra_n=extra.n, extra_peak=max(abs(extra.profile)) / extra.n)
    k = choice(a, b, check)
    i, j = check.ij[0][k], check.ij[1][k]
    row.update(
        at=int(p[i]),
        other=int(p[j]),
        first=a.same[k] / a.n,
        second=b.same[k] / b.n,
        endpoint_max=max(abs(check.delta[i]), abs(check.delta[j])) / check.n,
        max_change=max(abs(check.profile)) / check.n,
    )
    if extra is not None:
        row["extra_agreement"] = extra.same[k] / extra.n
    for h in LEVELS:
        success = repeat(a, b, h)
        row[f"pair_{h}"] = int(success.any())
        row[f"pairs_{h}"] = int(success.sum())
        row[f"endpoint_{h}"] = int((success & check.endpoints).any())
        row[f"whole_{h}"] = int((success & check.endpoints).any() and check.quiet)
        row[f"rule_{h}"] = int(min(clf["check_first"], clf["check_second"]) * 100 >= h)
        if extra is not None:
            repeated = repeat(check, extra, h)
            row[f"check_extra_{h}"] = int(repeated.any())
            row[f"best_extra_{h}"] = int(success[k] and repeated[k])
            row[f"rule_extra_{h}"] = int(
                row[f"rule_{h}"] and clf["extra_shift"] * 100 >= h
            )
    return row


def groups(rows):
    for panel in ("all", "singles", "doubles", "R", "W", "extra"):
        data = [
            r
            for r in rows
            if (
                panel == "all"
                or r["edit"][0] == panel
                or (panel == "singles" and "+" not in r["edit"])
                or (panel == "doubles" and "+" in r["edit"])
                or (panel == "extra" and "extra_n" in r)
            )
        ]
        for h in LEVELS:
            for screen in ("mean", "sites"):
                keep = [r for r in data if r["keep_" + screen]]
                row = dict(
                    panel=panel,
                    points=h,
                    screen=screen,
                    edits=len(data),
                    kept=len(keep),
                )
                for target in (
                    "pair",
                    "endpoint",
                    "whole",
                    "rule",
                    "best_extra",
                    "rule_extra",
                    "check_extra",
                ):
                    y = [r for r in data if r.get(f"{target}_{h}")]
                    found = [r for r in y if r["keep_" + screen]]
                    row[target] = len(y)
                    row[target + "_kept"] = len(found)
                    row[target + "_missed"] = len(y) - len(found)
                    row[target + "_windows"] = len({r["edit"][:3] for r in y})
                    row[target + "_windows_missed"] = len(
                        {r["edit"][:3] for r in y if not r["keep_" + screen]}
                    )
                yield row
