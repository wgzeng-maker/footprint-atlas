"""Change which positions represent each unaltered scrambled block."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm, prod
from footprint_atlas import interaction
from footprint_atlas.odds_change import conjunction
from patches.tables import data, emit, require

from . import audit, baseline, links

ALL = tuple(combinations(range(4), 2))
ENDS = (0, 3)
WIDTH = 522
HITS = ((1, 4, 9), (1, 5, 7))
WORDS = tuple(product(range(3), repeat=4))


def positions():
    result = {}
    for row in data(audit.OUT / "layout.csv"):
        k = int(row["sites"])
        p = tuple(int(row[c]) for c in ("left", "lost1", "lost2", "right"))
        require(
            p == tuple(sorted(set(p))) and result.setdefault(k, p) == p,
            "Wrong target positions",
        )
    return result


def edge_counts(hist, i, j, complete=False):
    h = [0] * 9
    for word, w in zip(WORDS, hist, strict=True):
        if not complete or 2 not in word:
            h[3 * word[i] + word[j]] += w
    return tuple(h)


def observations(local):
    hists = {}
    pos = positions()
    for r in data(audit.OUT / "four_probes.csv.gz"):
        key = tuple(
            r[k]
            for k in ("series", "level", "rep", "view", "background", "sites", "target")
        )
        h = tuple(map(int, r["cells"].split("|")))
        require(
            len(h) == 81
            and min(h) >= 0
            and sum(h) == int(r["total"]) > 0
            and key not in hists
            and tuple(map(int, r["positions"].split("|"))) == pos[int(key[-1])],
            "Unexpected four-probe summary",
        )
        require(
            edge_counts(h, *ENDS) == local[key], "Mismatch between two and four probes"
        )
        hists[key] = h
    require(len(hists) == 720, "Expected all scrambled blocks")
    return hists


def independent_upper(t):
    """Enumerate each 11 count under fixed margins and intersect their supports."""
    masses = []
    for (a, b, c, d), coefficient in zip(t, (1, -1, -1, 1), strict=True):
        mass = {}
        # Select the observed right-column total among the two rows. The
        # probability denominator is constant when all margins are fixed.
        for u in range(max(0, d - a), min(b + d, c + d) + 1):
            mass[(u - d) * coefficient] = comb(c + d, u) * comb(a + b, b + d - u)
        masses.append(mass)
    keys = set(masses[0]).intersection(*(set(m) for m in masses[1:]))
    w = {k: prod(r[k] for r in masses) for k in keys}
    return F(sum(q for k, q in w.items() if k >= 0), sum(w.values()))


def stress(h, spec, rep, v, score):
    a, b = interaction.completions(h)
    require(independent_upper(b) == score.increase, "Independent tail differs")
    cut = interaction.tipping(h, 1, links.FAMILY)
    step = F(1, lcm(*(sum(z) for z in h)))
    require(cut.rate >= step, "Failure before additional errors")
    q = interaction.witness(h, 1, cut.rate - step)
    require(
        40 * links.FAMILY * q.p <= 1 < 40 * links.FAMILY * cut.p,
        "Budget search incorrect",
    )
    row = dict(
        **spec,
        rep=rep,
        view=v,
        rate=links.fmt(float(cut.rate)),
        exact=str(cut.rate),
        last=links.probability(q.p),
        failure=links.probability(cut.p),
    )
    for name, x, budget, y in zip(
        ("base_wt", "base_alt", "later_wt", "later_alt"),
        h,
        cut.budgets,
        cut.tables,
        strict=True,
    ):
        row[name] = "|".join(map(str, x))
        row[name + "_errors"] = budget
        row[name + "_witness"] = "|".join(map(str, y))
    return row


def audit_original(row, full, main):
    sign = full.sign if full.passes(links.FAMILY) else 0
    require(sign == int(row["passed"]), "Original test mismatch")
    require(
        links.probability(main.adjusted(links.FAMILY)) == row["adjusted"],
        "Adjusted primary probability differs",
    )


def scan(local):
    pos = positions()
    hists = observations(local)
    cache = {
        (r["background"], int(r["slot"]), int(r["target"])): r
        for r in data(audit.OUT / "baseline.csv.gz")
        if (r["series"], r["baseline"], r["comparison"]) == baseline.PRIMARY
    }
    rows = []
    examples = []
    checks = []
    for item in links.ALL:
        b, k, t = item
        scrambled = k < t
        chosen = (int(b), k, t) in HITS
        for i, j in ALL if scrambled else (ENDS,):
            spec = dict(**links.design(item), probes=f"{i + 1}-{j + 1}")
            spec.update(left=pos[t][i], right=pos[t][j])
            row = spec.copy()
            for complete in (False, True) if scrambled else (False,):
                group = {}
                for v in baseline.VIEWS:
                    tests = []
                    for r in baseline.REPS:
                        h = baseline.cells(
                            hists if scrambled else local, baseline.PRIMARY, item, r, v
                        )
                        if scrambled:
                            h = [edge_counts(z, i, j, complete) for z in h]
                        ledgers = [audit.ledger(z) for z in h]
                        score = interaction.worst(ledgers)
                        tests.append(score)
                        if chosen and (i, j) == ENDS and not complete:
                            checks.append(stress(ledgers, spec, r, v, score))
                        if chosen:
                            before = links.changes(*h[:2])
                            after = links.changes(*h[2:])
                            examples.append(
                                dict(
                                    **spec,
                                    rep=r,
                                    view=v,
                                    all_four=complete,
                                    sizes="|".join(str(sum(z[:4])) for z in ledgers),
                                    base=links.fmt(before["log_odds"]),
                                    later=links.fmt(after["log_odds"]),
                                    net=links.fmt(
                                        after["log_odds"] - before["log_odds"]
                                    ),
                                    joint=links.fmt(after["both"] - before["both"]),
                                    down=links.probability(score.decrease),
                                    up=links.probability(score.increase),
                                )
                            )
                    group[v] = conjunction(tests)
                full = conjunction(group.values())
                if not complete and (i, j) == ENDS:
                    audit_original(cache.pop(item), full, group["gapped"])
                prefix = "four_" if complete else ""
                for v, z in (*group.items(), ("both", full)):
                    row[prefix + v] = z.sign if z.passes(WIDTH) else 0
                row[prefix + "adjusted"] = links.probability(full.adjusted(WIDTH))
            if not scrambled:
                for name in ("gapped", "relaxed", "both", "adjusted"):
                    row["four_" + name] = ""
            rows.append(row)
    require(
        len(checks) == 8 and len(rows) == WIDTH and not cache and len(examples) == 96,
        "Incomplete",
    )
    return rows, examples, checks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    tables = audit.local()
    rows, examples, checks = scan(tables)
    for f, r in (
        ("neighbors.csv", rows),
        ("interior.csv", examples),
        ("error_controls.csv", checks),
    ):
        emit(f, r, a.write, audit.OUT)


if __name__ == "__main__":
    main()
