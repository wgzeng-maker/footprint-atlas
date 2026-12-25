"""Coverage accounting and matched CPU inference, with restartable external caches."""

import argparse
import hashlib
import io
import json
import time

import numpy as np

from extract import agreement, digest, readback
from forecast import D, SIDE, load_model, query, sequences
from sources import cache_root, local_write, require


def select(data):
    tab, order, scores = agreement(data)
    which = data["version"]
    usable = (which >= 0) & (data["hp"] == order[which])
    n = np.bincount(which[usable], minlength=2)
    passed = min(scores) >= 0.95 and min(n) >= 20
    ref, alt = sequences(data)
    targets = np.array(
        [a == b and a in "AT" for a, b in zip(ref[512:1536], alt[512:1536])]
    )
    require(
        not np.any(data["calls"][:, ~targets] >= 0), "Read outside common A/T targets"
    )
    before = data["calls"][usable]
    calls = before.copy()
    calls[:, D <= 10] = -1
    shared = int(targets.sum())
    after = int((targets & (D > 10)).sum())
    observed = (calls >= 0).sum(axis=1)
    counts = {
        "overlap": int(data["counts"][0]),
        "mapped": int(data["counts"][1]),
        "spanning": int(data["counts"][2]),
        "tagged": int(tab.sum()),
        "matched": int(n.sum()),
        "smaller_group": int(min(n)),
        "min_agreement": float(min(scores)),
        "shared": shared,
        "before_calls": int((before >= 0).sum()),
        "targets": after,
        "calls": int(observed.sum()),
        "median_calls": float(np.median(observed)) if n.sum() else 0,
        "pass": int(passed),
    }
    return counts, dict(
        calls=calls,
        version=which[usable],
        keys=data["keys"][usable],
        rev=data["rev"][usable],
        seqs=(ref, alt),
    )


def panel(d, dev):
    items = []
    seen = set()
    for key, c, x, ref, alt in json.loads((d / "cohort.json").read_text()):
        if (c == "chr20") != dev:
            continue
        data = readback(d, key)
        require(
            str(data["site_sha"]) == digest(f"{c}:{x}:{ref}:{alt}"),
            "Cached target differs",
        )
        require(not seen.intersection(data["keys"]), "Duplicate molecule")
        seen.update(data["keys"])
        stats, item = select(data)
        items.append((key, stats, item))
    require(len(items) == (4 if dev else 48), "Incomplete selection")
    return items


def inputs_hash(item):
    h = hashlib.sha256()
    for value in (
        *item["seqs"],
        item["calls"].tobytes(),
        SIDE.astype(np.uint8).tobytes(),
    ):
        h.update(value if isinstance(value, bytes) else value.encode())
    return h.hexdigest()


def logits(d, key, item):
    with np.load(d / ("logits-" + key + ".npz"), allow_pickle=False) as f:
        require(str(f["inputs"]) == inputs_hash(item), "Forecast input mismatch")
        return f["profile"].astype(float), f["context"].astype(float)


def run(d, dev, refresh=False):
    items = panel(d, dev)
    passed = sum(s["pass"] for _, s, _ in items)
    print(
        passed,
        "of",
        len(items),
        "passed, total paired-group reads",
        sum(s["matched"] for _, s, _ in items if s["pass"]),
        flush=True,
    )
    require(passed >= (4 if dev else 24), "Insufficient data for this comparison")
    model = load_model(d)
    for key, stats, item in items:
        if not stats["pass"]:
            print(key, "excluded", flush=True)
            continue
        dst = d / ("logits-" + key + ".npz")
        if dst.is_file() and not refresh:
            logits(d, key, item)
            continue
        t = time.monotonic()
        profile, context = query(model, item["seqs"], item["calls"], verify=dev)
        stream = io.BytesIO()
        np.savez_compressed(
            stream,
            inputs=np.array(inputs_hash(item)),
            profile=profile.astype("f4"),
            context=context.astype("f4"),
        )
        local_write(dst, stream.getvalue())
        print(key, "complete", f"{time.monotonic() - t:.1f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("split", choices=["dev", "test"])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    run(cache_root(args.directory), args.split == "dev", args.refresh)
