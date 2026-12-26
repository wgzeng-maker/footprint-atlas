"""Direct archive recount and panel checks, without NumPy."""

from collections import Counter
from itertools import product
from math import isclose, log, prod, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from triples import terminal as term  # noqa: E402


def require(value, message):
    if not value:
        raise ValueError(message)


def raw(earlier, later):
    # Independent expression, using log odds within the first two slices.
    def measure(v):
        v = [t + 0.5 for t in v]
        ratios = [v[k] * v[k + 6] / (v[k + 2] * v[k + 4]) for k in (0, 1)]
        return ratios[1] / ratios[0], sum(1 / x for x in v)

    a, u = measure(earlier)
    b, v = measure(later)
    return log(b / a) / sqrt(u + v)


def check():
    term.check_summary()
    r = term.read("links")
    require(
        len(r) == 1484 and len({(t["edit"], t["band"]) for t in r}) == 1484,
        "Missing selections",
    )
    require(sum(int(x["triples"]) for x in r) == 81376368, "Wrong total")
    for label, n, repeat in (
        ("fixed", 77, 19),
        ("limited", 617, 105),
        ("room", 48, 15),
    ):
        require(len(list(term.filtered([label]))) == n, "Wrong resolution category")
        require(
            len(list(term.filtered([label, "repeated"]))) == repeat,
            "Wrong intersection",
        )
    require(
        all(int(t["complete"]) < 20 for t, _ in term.filtered(["weak"], "W00")),
        "Wrong coverage filter",
    )
    counts = Counter()
    for row in r:
        data = term.panel(row)
        e = data["example"]
        require(e is not None, "Unexpected empty selection")
        x, y, z = e["sites"]
        require((min(y - x, z - y) >= 50) == (row["band"] == "spaced"), "Wrong spacing")
        require(sum(e["observed"]["table"]) == int(row["measured"]), "Wrong coverage")
        for j in range(3):
            h = raw(e["original"][j], e["edited"][j])
            require(isclose(h, e["rank"][j], abs_tol=1e-10), "Incorrect signed score")
        repeated = all(e["rank"][j] * e["rank"][0] > 0 for j in (1, 2))
        require(e["repeat"] == repeated, "Sign check")
        require(isclose(max(e["tails"]), e["bound"], abs_tol=1e-10), "Crossed tails")
        require(0 < e["minimum"] <= e["bound"] <= 1, "Impossible tail bound")
        counts[row["band"], "repeat"] += repeated
        counts[row["band"], "passed"] += e["bound"] <= 0.05 / 742
        counts[row["band"], "attainable"] += e["minimum"] <= 0.05 / 742
        # All compatible values share the same 3 binary pair tables.
        v = term.view.together(e["edited"])
        g = e["groups_after"][3]

        def margin(tab):
            return tuple(
                sum(tab[t] for t in range(8) if (t & a) == b)
                for a in (3, 5, 6)
                for b in range(8)
                if b & a == b
            )

        m = margin(v)
        for n in range(g["low"], g["high"] + 1):
            trial = term.view.shifted(v, n)
            require(margin(trial) == m and trial[7] == n, "Incompatible trial")
    for band, what in product(("spaced", "nearby"), ("repeat", "passed", "attainable")):
        require(
            counts[band, what]
            == int(term.one("nominations", panel="all", band=band)[what]),
            "Wrong selection summary",
        )
    reserve = term.read("reserve")
    require(len(reserve) == 944, "Incomplete follow-up")
    for r in reserve:
        a, b = [term.split(r, k) for k in ("original", "edited")]
        require(sum(a) == sum(b) == int(r["rows"]), "Wrong additional depth")

        def favored(x, y):
            # Compare odds by cross multiplication, including all ties.
            u = [2 * n + 1 for n in x]
            v = [2 * n + 1 for n in y]
            first = prod((u if i.bit_count() % 2 == 0 else v)[i] for i in range(8))
            second = prod((v if i.bit_count() % 2 == 0 else u)[i] for i in range(8))
            return (first - second) * int(r["sign"]) > 0

        keep = favored(a[:8], b[:8]) and favored(a[8:], b[8:])
        require(keep == bool(int(r["repeat"])), "Wrong follow-up sign")
        for side in "ab":
            values = [float(r[f"{side}_power{k}"]) for k in (2, 4, 10)]
            require(
                values == sorted(values) and 0 <= values[0] <= values[-1] <= 1,
                "Bad power",
            )
    print(
        "Checked 1,484 triple choices against original and edited draws, every local slider count, and 944 sensitivity rows."
    )


if __name__ == "__main__":
    check()
