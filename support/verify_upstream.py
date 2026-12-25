"""Recheck the public source inventory and the MIT extract offline."""

import argparse
from hashlib import sha1, sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEPS = HERE / "vendor"
PINS = {
    "SMFNet": "c53dcf2ddd42cc224476fe781f8d957d0a24ffc1",
    "SMFNet_paper_analysis_code": "52c61298b2fcee5e00228955ef9f3fa026b9f2b5",
}
CALLER = Path("Processing_code/state_calling/call_states.py")


def verify_local():
    for file, digest in [
        ("call_states.py", "a376d2d87e26314d0b3f1686b66be6e462ae7a394cf4f102a9fe7ce827efd62f"),
        ("LICENSE", "66a54e8f976dab9e4ce56a99f49efa9482f19e26197456056a9ecd6abbfd475b"),
    ]:
        if sha256((DEPS / file).read_bytes()).hexdigest() != digest:
            raise ValueError("Changed upstream extract or license: " + file)


def verify(repo, root):
    inventory = (DEPS / (repo + ".git-blobs")).read_text().splitlines()
    for line in inventory:
        expect, rel = line.split("  ", 1)
        data = (root / rel).read_bytes()
        # Git blob object ID, for functional comparison to the API inventory.
        if sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest() != expect:
            raise ValueError("Git source changed at " + rel)
    if repo == "SMFNet_paper_analysis_code":
        lines = (root / CALLER).read_bytes().splitlines(keepends=True)
        body = b"".join(lines[15:19] + lines[20:24]) + b"\n\n" + b"".join(lines[31:183])
        if (DEPS / "call_states.py").read_bytes().split(b"\nOC_BORDER_VAL", 1)[1] != body.split(
            b"OC_BORDER_VAL", 1
        )[1] or (root / "LICENSE").read_bytes() != (DEPS / "LICENSE").read_bytes():
            raise ValueError("Verbatim extract changed")
    return len(inventory)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--core", type=Path, help="Local SMFNet checkout")
    cli.add_argument("--paper", type=Path, help="Local SMFNet_paper_analysis_code checkout")
    args = cli.parse_args()
    verify_local()
    print("Pinned paper code and MIT license verified.")
    for repo, root in zip(PINS, (args.core, args.paper), strict=True):
        if root:
            n = verify(repo, root)
            print(f"{n} listed blobs match {repo} at {PINS[repo]}.")
