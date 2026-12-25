"""Exact small-network check independent of the subset inequalities."""

from collections import defaultdict, deque


def unmatched(left, right):
    # Replicate each row to the common integer scale n_left*n_right.
    # A pair of row types can share mass iff at least one group is allowed by
    # both. Augment paths in this bipartite graph with integer residuals.
    n, m = sum(left), sum(right)
    source, sink = 0, 32
    cap = defaultdict(dict)

    def add(u, v, c):
        cap[u][v] = c
        cap[v][u] = 0

    for i in range(1, 16):
        if left[i]:
            add(source, i, m * left[i])
            for j in range(1, 16):
                if (i & j) and right[j]:
                    add(i, 16 + j, n * m)
        if right[i]:
            add(i + 16, sink, n * right[i])
    remaining = n * m
    while remaining:
        prev = {source: -1}
        todo = deque([source])
        while todo and sink not in prev:
            u = todo.popleft()
            for v, c in cap[u].items():
                if c and v not in prev:
                    prev[v] = u
                    todo.append(v)
        if sink not in prev:
            break
        hops = []
        v = sink
        while v != source:
            u = prev[v]
            hops.append((u, v))
            v = u
        take = min(cap[u][v] for u, v in hops)
        for u, v in hops:
            cap[u][v] -= take
            cap[v][u] += take
        remaining -= take
    return remaining
