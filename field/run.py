"""Rebuild the quantitative validation from measurements or verify its public tables."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

import numpy as np

import ranking
from signals import divide, rate_rows, check, METHODS, OUTCOMES

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
SELECTION = "f8ba12e8131fd67e9a8cd9ba4942bbfe21c65f110ea36e4ec7b881e38cbf1d82"
LEDGER = (
    "region",
    "chromosome",
    "status",
    "spanning",
    "matched",
    "smaller_group",
    "min_agreement",
    "smallest_stratum",
    "targets",
    "missing_fraction",
    "pilot_sites",
    "check_sites",
    "held_pairs",
    "distant_pairs",
    *METHODS,
    *OUTCOMES,
)


def measure(key, chrom, data):
    from panel import select
    from forecast import D

    stats, info = select(data)
    a, b = info["seqs"]
    use = np.flatnonzero(
        (D > 32)
        & np.array(
            [
                x == y and x in "AT"
                for x, y in zip(a[512:1536], b[512:1536], strict=True)
            ]
        )
    )
    calls = info["calls"][:, use]
    versions, orientations = info["version"], info["rev"]
    n = np.bincount(2 * versions + orientations, minlength=4)
    base = dict(
        region=key,
        chromosome=chrom,
        targets=len(use),
        missing_fraction=(calls < 0).mean() if calls.size else "",
        smallest_stratum=int(n.min()),
        **{
            k: stats[k]
            for k in ("spanning", "matched", "smaller_group", "min_agreement")
        },
    )
    if not stats["pass"]:
        return [dict(base, status="panel_checks")] * 2
    result = []
    for last in (False, True):
        group = divide(versions, orientations, info["keys"], last=last)
        if group is None:
            result.append(dict(base, status="insufficient_reads"))
        else:
            result.append(dict(base, **rate_rows(use, calls, group)))
    return result


def rebuild(cache):
    sys.path.insert(0, str(HERE.parent / "fiber"))
    from extract import digest, readback

    raw = (cache / "fresh.json").read_bytes()
    check(sha256(raw).hexdigest() == SELECTION, "Unexpected selection")
    seen = set()
    rows = []
    for key, chrom, center, a, b in json.loads(raw):
        data = readback(cache, key)
        check(
            str(data["site_sha"]) == digest(f"{chrom}:{center}:{a}:{b}"), "Stale cache"
        )
        check(not seen.intersection(data["keys"]), "Read used in two regions")
        seen.update(data["keys"])
        rows.append(measure(key, chrom, data))
    return tuple(list(v) for v in zip(*rows, strict=True))


def encode(rows, fields=None):
    stream = io.StringIO()
    writer = csv.DictWriter(
        stream, fieldnames=fields or list(rows[0]), lineterminator="\n"
    )
    writer.writeheader()
    for r in rows:
        writer.writerow(
            {
                k: format(v, ".16g") if isinstance(v, (float, np.floating)) else v
                for k, v in r.items()
            }
        )
    return stream.getvalue().encode()


def decode(blob):
    return list(csv.DictReader(io.StringIO(blob.decode())))


def inspect(rows):
    check(
        len(rows) == 280 and len({r["region"] for r in rows}) == 280,
        "Unexpected panel count",
    )
    check(len({r["chromosome"] for r in rows}) == 18, "Wrong chromosome count")
    for r in rows:
        check(r["chromosome"] == "chr" + r["region"].split("-")[0], "Wrong chromosome")
        if float(r["min_agreement"]) < 0.95 or int(r["smaller_group"]) < 20:
            status = "panel_checks"
        elif int(r["smallest_stratum"]) < 16:
            status = "insufficient_reads"
        elif int(r["pilot_sites"]) < 64:
            status = "pilot_sites"
        elif int(r["check_sites"]) < 64:
            status = "check_sites"
        else:
            status = "scored"
        check(status == r["status"], "Unexpected exclusion")
        if status != "scored":
            check(not any(r[k] for k in METHODS + OUTCOMES), "Unresolved region scored")
            continue
        sites = int(r["check_sites"])
        check(sites <= int(r["pilot_sites"]) <= int(r["targets"]), "Inconsistent mask")
        check(int(r["held_pairs"]) == sites * (sites - 1) // 2, "Lost pairs")
        check(
            0 < int(r["distant_pairs"]) <= int(r["held_pairs"]), "Wrong distant count"
        )
        check(all(0 <= float(r[k]) <= 1 for k in METHODS), "Score out of range")
        check(all(abs(float(r[k])) <= 1 for k in OUTCOMES), "Outcome out of range")


def derived(main, last):
    inspect(main)
    inspect(last)
    check(
        [r["region"] for r in main] == [r["region"] for r in last], "Different panels"
    )
    rows = ranking.prepared(main)
    reverse = ranking.prepared(last)
    cuts, ranks = ranking.ranking(rows)
    results, omit = ranking.summarize(rows)
    sensitivity = ranking.alternatives(rows, reverse)
    return dict(
        cuts=cuts, ranks=ranks, contrasts=results, omit=omit, sensitivity=sensitivity
    )


def tables(cache=None):
    names = ("regions", "reverse")
    if cache:
        artifacts = {
            k: encode(rs, LEDGER) for k, rs in zip(names, rebuild(cache), strict=True)
        }
    else:
        artifacts = {k: (RESULTS / f"{k}.csv").read_bytes() for k in names}
        for k, v in artifacts.items():
            check(
                sha256(v).hexdigest()
                == json.loads((RESULTS / "ledgers.json").read_text())[k],
                "Changed regional ledger",
            )
    artifacts["ledgers.json"] = (
        json.dumps(
            {k: sha256(v).hexdigest() for k, v in artifacts.items()},
            indent=2,
            sort_keys=True,
        )
        + "\n"
    ).encode()
    metrics = derived(*(decode(artifacts[k]) for k in names))
    output = {
        (k if k.endswith(".json") else k + ".csv"): v for k, v in artifacts.items()
    }
    output.update({k + ".csv": encode(v) for k, v in metrics.items()})
    return output


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cache", type=Path, help="External directory of extracted fiber data"
    )
    ap.add_argument(
        "--out",
        type=Path,
        help="New directory for derived statistics instead of checking them",
    )
    args = ap.parse_args()
    if args.out and args.out.exists():
        ap.error("Choose a new directory")
    results = tables(args.cache)
    if args.out:
        args.out.mkdir(parents=True)
    for name, data in results.items():
        if args.out:
            (args.out / name).write_bytes(data)
        else:
            check(data == (RESULTS / name).read_bytes(), "Mismatch in " + name)
    selected = decode(results["cuts.csv"])[0]
    print(f"{selected['regions']} regions scored. {selected['slots']} per shortlist.")
    for r in decode(results["contrasts.csv"]):
        if r["outcome"] == "agreement" and r["method"] in ("sites", "pairs"):
            print(
                f"{r['method']} minus {r['against']}  {float(r['gap']):+.6f}  [{float(r['lower']):+.6f}, {float(r['upper']):+.6f}]"
            )
    print(
        "Recounted from reads."
        if args.cache
        else "Recomputed from published regional summaries."
    )


if __name__ == "__main__":
    main()
