"""Check the shortcut on unpiloted substitutions. Keep identical coordinates explicit."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from .budget import fmt
from .flags import ENDPOINTS


def network(rows):
    links = defaultdict(set)
    for r in rows:
        b, c = int(r["b"]), int(r["c"])
        if b * c <= 0 or min(abs(b), abs(c)) < 7:
            raise ValueError("Unexpected link")
        links[r["edit"]].add((int(r["left"]), int(r["right"]), 1 if b > 0 else -1))
    return links


def ordered(rows, links, bases):
    """Enumerate all possible first choices, keeping each sibling as a separate test."""
    positions = defaultdict(list)
    rank = {(r["window"], r["offset"]): r["loss_first16"] for r in bases}
    sizes = Counter(r["window"] for r in bases)
    for r in rows:
        if r["window"].startswith("R"):
            positions[r["window"], r["offset"]].append(r)
    for (w, p), items in sorted(positions.items()):
        for one in items:
            for two in items:
                if one == two:
                    continue
                x, y = links[one["edit"]], links[two["edit"]]
                shared = x & y
                yield dict(
                    window=w,
                    position=p,
                    alternatives=len(items),
                    source=one["edit"],
                    target=two["edit"],
                    first=one["first"],
                    alpha=one["alpha"],
                    quiet=one["quiet"],
                    source_pairs=len(x),
                    target_pairs=len(y),
                    same_pairs=len(shared),
                    reversed_pairs=sum((i, j, -d) in x for i, j, d in y),
                    primary_kept=int(rank[w, p] <= (sizes[w] + 1) // 2),
                )


def stats(comparisons):
    for method in ("first", "alpha", "uniform"):
        total = Counter()
        for r in comparisons:
            weight = F(1, r["alternatives"]) if method == "uniform" else F(r[method])
            a = bool(r["source_pairs"])
            b = bool(r["target_pairs"])
            c = bool(r["same_pairs"])
            quiet = bool(r["quiet"])
            signals = dict(
                siblings=True,
                flagged=b,
                both=a and b,
                shared=c,
                opposite=bool(r["reversed_pairs"]),
                quiet=quiet,
                quiet_flagged=quiet and b,
                no_flag=not a,
                no_flag_but_sibling=not a and b,
            )
            total.update({k: v * weight for k, v in signals.items()})
        yield dict(choice=method, **{k: fmt(v) for k, v in total.items()})


def context(rows, flags):
    for group in ("R", "W"):
        for context in ("direct", "near", "far"):
            subset = [
                r
                for r in rows
                if r["window"].startswith(group) and r["context"] == context
            ]
            for strong in ("all", 0, 1):
                selected = [
                    r for r in subset if strong == "all" or r["prior"] == strong
                ]
                yield dict(
                    group=group,
                    context=context,
                    prior=strong,
                    windows=len({r["window"] for r in selected}),
                    positions=len({(r["window"], r["offset"]) for r in selected}),
                    edits=len(selected),
                    **{
                        k: sum(int(flags[r["edit"]][k]) > 0 for r in selected)
                        for k in ENDPOINTS
                    },
                )
