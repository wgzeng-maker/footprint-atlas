"""Choose positions from sequence scores and pilot draws before joining any outcomes."""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256

from hidden.audit import unpack
from patches.tables import data, require
from .flags import ROOT, coordinates

DEPTH = {"first16": (0, 16), "first64": (0, 64), "last16": (48, 16)}
SCORES = (
    "motif",
    *(f"{how}_{block}" for how in ("loss", "alpha", "all") for block in DEPTH),
)


@dataclass(frozen=True)
class Candidate:
    window: str
    tag: str
    loss: Decimal | None
    strong: bool

    @property
    def edit(self):
        return self.window + "-" + self.tag

    @property
    def offset(self):
        return int(self.tag[1:-1])


def candidates():
    path = ROOT.parent / "hidden/results/primary.csv"
    require(
        sha256(path.read_bytes()).hexdigest()
        == "98f863b25177dc22e32141e4259e189e806fac453746ddf523978664678fcbd0",
        "Unexpected motif source",
    )
    panels = defaultdict(lambda: defaultdict(list))
    for r in data(path):
        if r["changes"] != "1":
            continue
        w, t = r["edit"].split("-")
        loss = (
            None
            if r["motif_status"] != "scored"
            else Decimal(r["wt_bits"]) - Decimal(r["edit_bits"])
        )
        item = Candidate(w, t, loss, r["prior"] == "1")
        panels[w][item.offset].append(item)
    return panels


def representative(items):
    """Take largest loss, missing last. At one coordinate the reference score is fixed."""
    return min(
        items,
        key=lambda a: (a.loss is None, -a.loss if a.loss is not None else 0, a.tag),
    )


def pilot(raw, item, start, depth):
    require(start >= 0 and depth > 0 and start + depth <= 64, "Outside pilot")
    panel = raw[item.window]
    pos = coordinates(panel, item.tag)
    mask = ((1 << depth) - 1) << start
    changes = [
        abs(
            (panel["WT"][p] & mask).bit_count()
            - (panel[item.tag][p] & mask).bit_count()
        )
        for p in pos
    ]
    return F(sum(changes), depth * len(pos)), F(max(changes), depth)


def measure_position(items, method, observe):
    """Only request a pilot for a substitution used by this rule."""
    first = representative(items)
    if method == "motif":
        return int(first.strong), int(first.loss is not None), first.loss or 0
    which, block = method.split("_")
    subset = {
        "loss": [first],
        "alpha": [min(items, key=lambda a: a.tag)],
        "all": items,
    }[which]
    return (max(observe(a, *DEPTH[block])[0] for a in subset),)


def order(panel, method, observe):
    values = {
        p: measure_position(items, method, observe)
        for p, items in sorted(panel.items())
    }
    # Values inserted by ascending coordinate. Stable sort preserves this tie rule.
    return {p: i for i, p in enumerate(sorted(values, key=values.get, reverse=True), 1)}


def pilots():
    panels = candidates()
    raw = unpack()
    rows = []
    bases = []
    cache = {}

    def observe(a, start, depth):
        key = (a, start, depth)
        if key not in cache:
            cache[key] = pilot(raw, a, start, depth)
        return cache[key]

    for w, panel in sorted(panels.items()):
        require(
            {a.tag for group in panel.values() for a in group}
            == {k for k in raw[w] if k != "WT" and "+" not in k},
            "Missing version",
        )
        ranks = {m: order(panel, m, observe) for m in SCORES}
        for p, items in sorted(panel.items()):
            d = min(abs(x - p) for x in raw[w]["WT"])
            first = representative(items)
            alpha = min(items, key=lambda a: a.tag)
            cohort = "direct" if d == 0 else "near" if d <= 5 else "far"
            for a in sorted(items, key=lambda t: t.tag):
                row = dict(
                    edit=a.edit,
                    window=w,
                    offset=p,
                    nearest=d,
                    context=cohort,
                    alternatives=len(items),
                    loss=a.loss if a.loss is not None else "",
                    prior=int(a.strong),
                    first=int(a == first),
                    alpha=int(a == alpha),
                )
                for block, (start, n) in DEPTH.items():
                    mean, peak = observe(a, start, n)
                    row[block] = str(mean)
                    if block == "first64":
                        row["quiet"] = int(peak <= F(1, 20))
                rows.append(row)
            bases.append(
                dict(
                    window=w,
                    offset=p,
                    alternatives=len(items),
                    first=first.edit,
                    alpha=alpha.edit,
                    **{k: r[p] for k, r in ranks.items()},
                )
            )
    require(len(rows) == 742 and len(bases) == 505, "Candidate inventory")
    return rows, bases
