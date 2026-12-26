"""Rotate the response position and evaluate all four groups from saved counts."""

from itertools import product

ROLES = ("left", "middle", "right")
EVEN = (0, 3, 5, 6)
ODD = (1, 2, 4, 7)


def permute(counts, response, alphabet=2):
    """Return the counts in grouping site, response, grouping site order."""
    if response not in ROLES or alphabet not in (2, 3) or len(counts) != alphabet**3:
        raise ValueError("Unknown response position or cell count")
    z = ROLES.index(response)
    a, b = (i for i in range(3) if i != z)
    v = [0] * len(counts)
    for pos, c in zip(product(range(alphabet), repeat=3), counts, strict=True):
        k = pos[a] * alphabet**2 + pos[z] * alphabet + pos[b]
        v[k] = c
    return v


def shelves(counts):
    """Group by the two outer sites and ask about the middle one."""
    if len(counts) != 8 or min(counts) < 0:
        raise ValueError("Need all eight binary counts")
    down = min(counts[k] for k in ODD)
    up = min(counts[k] for k in EVEN)
    out = []
    for i in (0, 1, 4, 5):
        n = int(counts[i] + counts[i + 2])
        y = int(counts[i + 2])
        lo, hi = (y - down, y + up) if i + 2 in ODD else (y - up, y + down)
        out.append(dict(n=n, marked=y, low=int(lo), high=int(hi)))
    return out


def missing(table):
    """Individual sharp ranges, allowing all completions of every missing call."""
    if len(table) != 27 or min(table) < 0:
        raise ValueError("Expected 27 nonnegative counts")
    groups = []
    for a, b in product(range(2), repeat=2):
        fixed = [0, 0, 0]
        optional = [0, 0, 0]
        for (i, j, k), n in zip(product(range(3), repeat=3), table, strict=True):
            if i == a and k == b:
                fixed[j] += n
            elif i in (a, 2) and k in (b, 2):
                optional[j] += n
        known = sum(fixed)
        upper_n = known + sum(optional)
        neg, pos, _ = fixed
        lo = hi = None
        if upper_n:
            bottom = known + optional[0] + optional[2]
            top = known + optional[1] + optional[2]
            lo = pos / bottom if bottom else 1.0
            hi = 1 - neg / top if top else 0.0
        groups.append(
            dict(
                n=pos + neg, marked=pos, minimum=known, maximum=upper_n, low=lo, high=hi
            )
        )
    return groups


def orient(e, response):
    """Return a copy for display with the requested site in the middle."""
    if response == "middle":
        return e
    center = ROLES.index(response)
    i, j = [v for v in range(3) if v != center]
    copy = {**e, "sites": [e["sites"][h] for h in (i, center, j)]}
    for name, label in (("original", "groups_before"), ("edited", "groups_after")):
        copy[name] = [permute(row, response) for row in e[name]]
        copy[label] = shelves([x + y for x, y in zip(*copy[name][1:], strict=True)])
    if e["observed"] is not None:
        tab = permute(e["observed"]["table"], response, 3)
        copy["observed"] = {**e["observed"], "groups": missing(tab), "table": tab}
    return copy
