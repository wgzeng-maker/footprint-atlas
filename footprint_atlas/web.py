"""A portable, network-free viewer. User labels are JSON strings, never markup."""

import base64
import hashlib
from pathlib import Path


def render(payload, view="view"):
    if view not in (
        "view",
        "within",
        "triples",
        "labels",
        "combinations",
        "coupling",
        "changes",
        "letters",
        "compact",
    ):
        raise ValueError("Unknown report type")
    folder = Path(__file__).parent
    template = (folder / (view + ".html")).read_text(encoding="utf-8")
    script = (folder / (view + ".js")).read_text(encoding="utf-8")
    if view in {"letters", "compact"}:
        shared = (folder / "count_reader.js").read_text(encoding="utf-8")
        script = script.replace("/*@@COUNT_READER@@*/\n", shared)
    if view == "compact":
        trios = (folder / "sides.js").read_text(encoding="utf-8")
        script = script.replace("/*@@SIDES@@*/\n", trios)
    styles = (folder / (view + ".css")).read_text(encoding="utf-8")
    script_hash = base64.b64encode(hashlib.sha256(script.encode()).digest()).decode()
    safe = (
        payload.replace("&", r"\u0026").replace("<", r"\u003c").replace(">", r"\u003e")
    )
    return (
        template.replace("@@HASH@@", script_hash)
        .replace("@@STYLE@@", styles)
        .replace("@@SCRIPT@@", script)
        .replace("@@PAYLOAD@@", safe)
    )
