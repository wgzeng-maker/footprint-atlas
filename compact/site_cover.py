"""Exact minimum site count for these small networks, independently of pair cost."""


def smallest(needs, seed):
    if not needs:
        return (), 0
    nodes = sorted(
        set().union(*(set(pair) for group in needs.values() for pair in group))
    )
    ids = {p: 1 << i for i, p in enumerate(nodes)}
    masks = [
        tuple(sorted({ids[a] | ids[b] for a, b in options}))
        for options in needs.values()
    ]
    masks.sort(key=len)
    if any(not opts for opts in masks):
        raise ValueError("An obligation cannot be met")
    start = {p for pair in seed for p in pair}
    best = sum(ids[p] for p in start)
    if not all(any(x & best == x for x in group) for group in masks):
        raise ValueError("Need a feasible initial site set")
    seen = set()

    def visit(chosen):
        nonlocal best
        if chosen in seen or chosen.bit_count() >= best.bit_count():
            return
        seen.add(chosen)
        if len(seen) > 250000:
            raise ValueError("Exact site check exceeded its small-panel limit")
        # For each unmet target enumerate the missing endpoints of one
        # admissible pair. A proper superset can always be added later.
        step = None
        remaining = best.bit_count() - chosen.bit_count() - 1
        touched = bound = 0
        for group in masks:
            add = {m & ~chosen for m in group}
            if 0 in add:
                continue
            single = 0
            for x in add:
                if x.bit_count() == 1:
                    single |= x
            options = {x for x in add if x.bit_count() == 1 or not single & x}
            if not single and remaining < 2:
                return
            scope = 0
            for x in options:
                scope |= x
            # A disjoint set of possible additions contributes separately.
            if not (scope & touched):
                bound += 1 if single else 2
                if bound > remaining:
                    return
                touched |= scope
            if step is None or len(options) < len(step):
                step = options
        if step is None:
            best = chosen
            return
        for x in sorted(step, key=lambda a: (a.bit_count(), a)):
            visit(chosen | x)

    visit(0)
    return tuple(p for p in nodes if best & ids[p]), len(seen)
