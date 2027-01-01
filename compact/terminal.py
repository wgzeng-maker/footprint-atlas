"""Query the identical counts in the committed offline network."""

import json
from pathlib import Path
from footprint_atlas import compact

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


def show(key=None, pair=None, compare=False, choose=False, trio=None):
    key = (key or "").upper()
    doc = read()
    if not key:
        compact.show(doc)
        print("\nRead one window    python3 -S review.py compact R04")
        print("Compare lists      python3 -S review.py compact R01-A923T --compare")
        print("Middle position    python3 -S review.py compact R01-G922C --sides")
        print(
            "Inspect one link   python3 -S review.py compact R01-G922C --pair 882 916"
        )
    elif "-" in key:
        compact.show(
            doc, edit=key, pair=pair, compare=compare, choose=choose, trio=trio
        )
    else:
        compact.show(doc, window=key, pair=pair)
