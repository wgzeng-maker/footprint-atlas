"""Score from B and C alone. No early-pilot calls or motif scores enter the labels."""

import argparse
from itertools import combinations
from pathlib import Path

from hidden.audit import unpack
from patches.tables import data, emit, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
MASK = (1 << 64) - 1
ENDPOINTS = ("pair10", "pair15", "pair20", "within_bc", "within_cb")


def coordinates(panel, edit):
    base = int(edit[1:-1])
    require(
        edit != "WT" and "+" not in edit and panel["WT"].keys() == panel[edit].keys(),
        "Require a single edit preserving the grid",
    )
    positions = sorted(p for p in panel[edit] if abs(p - base) > 5)
    require(len(positions) >= 2, "No shared pair")
    return positions


def conditional(x, y, u, v):
    """Signed numerator and denominator for a change needing paired information."""
    a, b = x[1], y[1]
    c, d = u[1], v[1]
    if min(a, c) < 16:
        return 0, 1
    delta = (u[0] & v[0]).bit_count() * a - (x[0] & y[0]).bit_count() * c
    if abs(delta) * 10 < a * c:
        return 0, 1
    lo = max(0, c + d - 64) * a - min(a, b) * c
    hi = min(c, d) * a - max(0, a + b - 64) * c
    if max(lo, -hi) * 10 >= a * c:
        return 0, 1
    return delta, a * c


def block(x, pos, offset):
    out = {}
    for p in pos:
        word = (x[p] >> offset) & MASK
        out[p] = word, word.bit_count()
    return out


def screen(panel, edit):
    pos = coordinates(panel, edit)
    ref, alt = panel["WT"], panel[edit]
    rb, rc, ab, ac = (
        block(matrix, pos, offset) for matrix in (ref, alt) for offset in (64, 128)
    )
    hits = []
    best = [None, None]
    for i, j in combinations(pos, 2):
        b = (rb[i][0] ^ rb[j][0]).bit_count() - (ab[i][0] ^ ab[j][0]).bit_count()
        c = (rc[i][0] ^ rc[j][0]).bit_count() - (ac[i][0] ^ ac[j][0]).bit_count()
        if min(abs(b), abs(c)) >= 7 and b * c > 0:
            hits.append((i, j, b, c))
        qb = conditional(rb[i], rb[j], ab[i], ab[j])
        qc = conditional(rc[i], rc[j], ac[i], ac[j])
        for k, (first, other) in enumerate(((qb, qc), (qc, qb))):
            n, d = first
            if n and (not best[k] or abs(n) * best[k][3] > abs(best[k][2]) * d):
                best[k] = i, j, n, d, *other
    status = dict(sites=len(pos), pairs=len(pos) * (len(pos) - 1) // 2)
    for t in (10, 15, 20):
        status[f"pair{t}"] = sum(
            100 * min(abs(b), abs(c)) >= 64 * t for _, _, b, c in hits
        )
    for k, label in enumerate(("bc", "cb")):
        row = best[k]
        status[f"within_{label}"] = int(bool(row and row[2] * row[4] > 0))
        for name, num in zip(
            ("left", "right", "num", "den", "check_num", "check_den"), row or ("",) * 6
        ):
            status[f"{label}_{name}"] = num
    return status, hits


def run(write=False):
    archive = unpack()
    gates = {r["edit"]: r for r in data(ROOT.parent / "hidden/results/gates.csv")}
    inventory = []
    links = []
    for w, panel in sorted(archive.items()):
        for tag in sorted(t for t in panel if t != "WT" and "+" not in t):
            edit = f"{w}-{tag}"
            status, hits = screen(panel, tag)
            require(
                all(
                    int(gates[edit][f"pairs_{t}"]) == status[f"pair{t}"]
                    for t in (10, 15, 20)
                ),
                "Agreement benchmark mismatch",
            )
            inventory.append(dict(edit=edit, **status))
            links.extend(
                dict(edit=edit, left=i, right=j, b=b, c=c) for i, j, b, c in hits
            )
    require(
        len(inventory) == 742 and sum(r["pairs"] for r in inventory) == 2610262,
        "Incorrect coverage",
    )
    emit("flags.csv.gz", inventory, write, OUT)
    emit("pairs.csv.gz", links, write, OUT)
    for cohort in ("R", "W"):
        rows = [r for r in inventory if r["edit"].startswith(cohort)]
        print(cohort, len(rows), {k: sum(bool(r[k]) for r in rows) for k in ENDPOINTS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
