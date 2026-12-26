"""Site and pair sensitivity to the exclusion radius. No new triangle tests."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from footprint_atlas import data, shapes
from footprint_atlas.core import check
from footprint_atlas.combination_search import pair_tables, Hit, signed
from footprint_atlas.combination_evidence import check_event
from footprint_atlas.combination_scan import opportunities
from patches.tables import emit

OUT = Path(__file__).resolve().parent / "results"
RADII = (0, 5, 15, 25, 50)


def event(t, q, indices, k, h, grid, total, x):
    cols = (int(k),) if indices is None else tuple(int(ix[k]) for ix in indices)
    f = "site" if indices is None else "pair"
    counts = tuple(tuple(v) for v in t[:, :, k].tolist())
    hit = Hit(f, q.shape[1], q.shape[1], h, cols, (), counts)
    return check_event(hit, x, grid.sites, grid.original, total)


def scan(blocks, radius, total):
    for w in blocks:
        g = shapes.prepare(w, radius, keep_sparse=True)
        site, pair, coords = pair_tables(g.versions[:, :64])
        for i, j, meta in opportunities(w):
            x = g.versions[[0, i, j]]
            for t, indices in ((site, None), (pair, coords)):
                f = "site" if indices is None else "pair"
                q = signed(t, (i, j))
                if not q.shape[1]:
                    yield meta["key"], f, dict(status="unresolved"), None
                    continue
                scores = -np.minimum(q, 0).sum(axis=0)
                top = int(scores.max())
                tied = np.flatnonzero(scores == top)
                if not top:
                    yield meta["key"], f, dict(status="no warning"), None
                    continue
                tables = t[[0, i, j]]

                def pick(k):
                    return event(tables, q, indices, k, len(tied), g, total, x)

                r = pick(tied[0])
                alternatives = []
                if r["status"] == "passed" and f == "pair" and radius == 5:
                    for k in tied:
                        alt = pick(k)
                        held = []
                        for v in np.split(x[:, 64:], 2, axis=1):
                            oc = v.sum(axis=1, dtype=int)
                            est = oc[1] + oc[2] - oc[0]
                            deficit = np.maximum(0, np.maximum(est - 64, -est))
                            held.append(
                                [
                                    int(
                                        deficit[list(int(vv[k]) for vv in coords)].max()
                                    ),
                                    int(deficit.max()),
                                ]
                            )
                        alternatives.append((alt, held))
                yield meta["key"], f, r, alternatives


def recount(blocks, write=False):
    total = 5 * sum(1 for w in blocks for _ in opportunities(w))
    check(total == 48725, "Candidate inventory")
    ledger = []
    marginals = []
    flags = []
    leads = {}
    for radius in RADII:
        stats = Counter()
        results = {}
        for key, f, r, others in scan(blocks, radius, total):
            panel = key[0]
            status = r["status"]
            stats[panel, f, status] += 1
            if f != "pair":
                continue
            if status == "passed":
                leads[key] = True
            if others:
                for ix, (alt, held) in enumerate(others):
                    marginals.append(
                        dict(
                            combination=key,
                            index=ix + 1,
                            tied=alt["tied"],
                            left=alt["sites"][0],
                            right=alt["sites"][1],
                            status=alt["status"],
                            pilot=alt["change"][0],
                            check_one=alt["change"][1],
                            check_two=alt["change"][2],
                            best_here_one=held[0][0],
                            best_here_two=held[1][0],
                            best_any_one=held[0][1],
                            best_any_two=held[1][1],
                            adjusted=f"{min(1, total * alt['p']):.10g}",
                        )
                    )
            results[key] = {
                k: r[k] for k in ("status", "sites", "blocks", "change", "p") if k in r
            }
        for panel in "RW":
            for f in ["site", "pair"]:

                def n(s):
                    return stats[panel, f, s]

                ledger.append(
                    dict(
                        radius=radius,
                        panel=panel,
                        family=f,
                        unresolved=n("unresolved"),
                        no_warning=n("no warning"),
                        weakened=n("weakened"),
                        repeated_only=n("repeated"),
                        passed=n("passed"),
                    )
                )
        flags.append(results)
    shots = []
    for key in sorted(leads):
        for radius, result in zip(RADII, flags, strict=True):
            r = result[key]
            c = r.get("change", [""] * 3)
            shots.append(
                dict(
                    combination=key,
                    radius=radius,
                    status=r["status"],
                    sites=" ".join(map(str, r.get("sites", []))),
                    pilot=c[0],
                    check_one=c[1],
                    check_two=c[2],
                    blocks_positive=sum(v > 0 for v in r.get("blocks", []))
                    if "blocks" in r
                    else "",
                    adjusted=f"{min(1, total * r['p']):.10g}" if "p" in r else "",
                )
            )
    for name, rows in [("guards", ledger), ("examples", shots), ("tied", marginals)]:
        emit(name + ".csv", rows, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    recount(list(data.files("archive")), parser.parse_args().write)
