"""Recount the reported denominators and flag any drift in the key comparisons."""

from collections import defaultdict
from .study import OUT
from patches.tables import data, require


def paired_advantage(rows, controls):
    both = defaultdict(list)
    for r in rows:
        both[r["series"], r["setting"]].append(
            all(float(r["motif"]) < float(r[m]) for m in controls)
        )
    require(
        len(both) == 24 and all(len(z) == 2 for z in both.values()),
        "Settings or replicate count changed",
    )
    return sum(all(z) for z in both.values())


def verify():
    panel = data(OUT / "panels.csv")
    require(
        len(panel) == 72
        and sum(int(r["forced_pairs"]) for r in panel) == 136
        and sum(int(r["forced_pairs"]) > 0 for r in panel) == 38,
        "Missing-call results",
    )
    for prefix, expected in (("complete", (69, 69, 4)), ("fixed", (57, 57, 3))):
        pairs = sum(float(r[prefix + "_pairs"]) > 0 for r in panel)
        shared = sum(float(r[prefix + "_shared"]) > 0 for r in panel)
        extra = sum(int(r[prefix + "_extra"]) for r in panel)
        require((pairs, shared, extra) == expected, "Joint fit changed")
    held = [r for r in data(OUT / "hidden.csv.gz") if r["where"] == "changed"]
    require(
        len(held) == 72
        and sum(int(r["shared_hit"]) for r in held) == 54
        and sum(int(r["shared_tighter"]) for r in held) == 10,
        "Primary range counts",
    )
    stress = data(OUT / "stress.csv")
    rows = {(r["case"], r["sample"], r["method"]): float(r["mae_pp"]) for r in stress}
    require(len(rows) == 300, "Treatment count changed")
    for (view, label, m), val in rows.items():
        if m == "shared" and (view == "gapped" or label == "all"):
            require(
                val > rows[view, label, "motif_odds"], "Check the reported comparisons"
            )
    changed = data(OUT / "change_scores.csv.gz")
    for mode, outcome, controls, n in (
        ("gapped", "joint", ("common", "line"), 21),
        ("gapped", "joint", ("common", "line", "nearest"), 9),
        ("gapped", "within", ("common", "line"), 22),
        ("gapped", "within", ("common", "line", "nearest"), 6),
        ("gapped", "joint", tuple(f"cut{i}" for i in range(1, 10)), 15),
        ("relaxed", "joint", ("common", "line"), 22),
        ("complete", "joint", ("common", "line"), 16),
        ("unique", "joint", ("common", "line"), 18),
    ):
        sub = [r for r in changed if r["view"] == mode and r["outcome"] == outcome]
        require(paired_advantage(sub, controls) == n, "Two-sequence check changed")
    screen = data(OUT / "edits.csv")
    require(
        len(screen) == 742 and sum(bool(r["left"]) for r in screen) == 371,
        "Mouse eligibility",
    )
    mr = data(OUT / "mouse.csv.gz")
    for batch in ("second", "third"):
        dense = [r for r in mr if r["batch"] == batch and r["group"] == "dense"]
        require(
            len(dense) == 206
            and len({r["window"] for r in dense}) == 10
            and sum(int(r["shared_tighter"]) for r in dense) == 23,
            "Mouse coverage",
        )
        means = {
            r["method"]: r
            for r in data(OUT / "mouse_scores.csv")
            if r["batch"] == batch and r["group"] == "dense" and r["outcome"] == "joint"
        }
        for w in ("window_mae_pp", "edit_mae_pp"):
            require(
                float(means["mean_odds"][w]) < float(means["shared"][w]),
                "Mouse decision changed",
            )
    proofs = sum(
        len(data(OUT / file))
        for file in ("proofs.csv.gz", "stress_proofs.csv.gz", "mouse_proofs.csv.gz")
    )
    require(proofs == 5610, "Verification count")
    print("Checked measured settings, mouse edits, fitted bounds and comparison rules.")


if __name__ == "__main__":
    verify()
