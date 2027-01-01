"""Query the identical counts in the committed offline network."""

import json
from pathlib import Path
from footprint_atlas import compact, sides

PATH = Path(__file__).with_name("network.html")


def read(path=PATH):
    raw = path.read_text(encoding="utf-8")
    marker = '<script type="application/json" id="payload">'
    if raw.count(marker) != 1:
        raise ValueError("Expected one embedded network")
    doc = json.loads(raw.split(marker, 1)[1].split("</script>", 1)[0])
    if doc.get("format") != compact.FORMAT:
        raise ValueError("Wrong network format")
    return doc


def repetitions(doc):
    for w in doc["windows"]:
        for r in w["edits"]:
            item = r["sides"].get("pairs")
            if item and item.get("repeat"):
                p = item["sites"]
                yield (
                    r["edit"],
                    p,
                    sides.estimates(w, r, p)["Pooled"],
                    sides.observed(w, p),
                )


def story(doc):
    key = "R01-G922C"
    _, p, (wt, alt), obs = next(r for r in repetitions(doc) if r[0] == key)
    i, j, k = p
    print(f"Change G to C at base 922 in region R01. Read sites {i}, {j} and {k}.")
    print("Keep molecules where the outer positions disagree about protection.")
    print(f"How often does the middle position ({j}) match the left ({i})?\n")
    for label, v in (
        ("Measured original", obs),
        ("Predicted original", wt),
        ("Predicted edit", alt),
    ):
        n = round(24 * v["rate"])
        print(f"{label:<20} {'#' * n}{'.' * (24 - n)}   {sides.fmt(v)}")
    print(
        f"\nMissing calls allow {sides.interval(obs['conditional'])} on the original sample."
    )
    print(
        "The original favors the right. A left preference after the edit is a prediction."
    )
    print("This compares groups of molecules. It cannot show one molecule changing.")


def shortlist(doc):
    print(
        "Middle position matches the left among predictions with different outer calls."
    )
    print(
        "Extra prediction halves passed at the same three positions in both sequences."
    )
    print(
        "An asterisk means missing calls cannot reverse or tie the measured original lead.\n"
    )
    print(
        "Edit          Left   Middle   Right   Original    Edited   All calls on original"
    )
    for edit, (i, j, k), (a, b), obs in repetitions(doc):
        lo, hi = obs["score"]
        mark = "*" if lo > 0 or hi < 0 else ""
        print(
            f"{edit:<13} {i:>4} {j:>8} {k:>7}   {sides.pct(a['rate']):>7}   {sides.pct(b['rate']):>7}     {obs['complete']}/{obs['n']}{mark}"
        )
    print(
        "\nSeveral edits reuse the same original and sites. Edits were never measured."
    )
    print(
        "The cutoff is descriptive. Allowing dependence within seeds weakens the evidence."
    )


def decision():
    from triage.flags import data
    from .study import OUT

    scores = {
        r["method"]: r for r in data(OUT / "side_reuse.csv") if r["region"] == "all"
    }
    spacing = {
        r["method"]: r["maximum"]
        for r in data(OUT / "side_spacing.csv")
        if r["gap"] == "0" and r["include_edits"] == "0"
    }
    print("Would more predictions here tell us which method works best?")
    print(
        f"One nomination per edit. {scores['pairs']['tested']} edits with extra model draws.\n"
    )
    print("Method               Repeats   Bases   Trios   Disjoint   Regions")
    for key, label in (
        ("pairs", "Paired calls"),
        ("shared", "Shared odds"),
        ("reference", "Original odds"),
        ("sites", "Site percentages"),
    ):
        v = scores[key]
        print(
            f"{label:<20} {v['edits']:>7} {v['bases']:>7} {v['trios']:>7} {spacing[key]:>10} {v['regions']:>9}"
        )
    print("Disjoint means distinct edited bases with no shared readout.\n")
    s = scores["shared"]
    print(
        f"Across {s['tested_regions']} regions, paired calls won {s['pair_wins']}, shared odds won {s['other_wins']}, and {s['ties']} tied."
    )
    print("Keep the viewer. Hold a larger run until we have new, independent regions.")
    print("These are selected model results. Edited DNA was never measured here.")


def show(key=None, pair=None, compare=False, choose=False, trio=None):
    key = (key or "").upper()
    if key == "DECISION" and not any((pair, compare, choose, trio)):
        return decision()
    doc = read()
    if not key:
        compact.show(doc)
        print("\nShort example      python3 -S review.py compact story")
        print("Repeated trios     python3 -S review.py compact repeats")
        print("Method comparison  python3 -S review.py compact decision")
        print("\nRead one window    python3 -S review.py compact R04")
        print("Compare lists      python3 -S review.py compact R01-A923T --compare")
        print("Middle position    python3 -S review.py compact R01-G922C --sides")
        print(
            "Inspect one link   python3 -S review.py compact R01-G922C --pair 882 916"
        )
    elif key in ("STORY", "REPEATS") and not any((pair, compare, choose, trio)):
        (story if key == "STORY" else shortlist)(doc)
    elif "-" in key:
        compact.show(
            doc, edit=key, pair=pair, compare=compare, choose=choose, trio=trio
        )
    else:
        compact.show(doc, window=key, pair=pair)
