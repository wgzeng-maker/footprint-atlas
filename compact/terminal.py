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


def show(key=None, pair=None, compare=False, choose=False, trio=None):
    key = (key or "").upper()
    doc = read()
    if not key:
        compact.show(doc)
        print("\nShort example      python3 -S review.py compact story")
        print("Repeated trios     python3 -S review.py compact repeats")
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
