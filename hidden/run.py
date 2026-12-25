"""Recompute and verify the hidden-pattern screen entirely from saved data."""

import argparse
import csv
import gzip
import io
from pathlib import Path

import numpy as np

import controls
import distance
from noise import stress
from pairs import retained
from saved import HERE, load, measured, require, tails
from paired_scan import panel
from triage import decide, eligibility

OUT = HERE / "results"
COMPRESS = {"cuts", "chosen", "rotations", "positions", "distance"}


def positions(windows, observed):
    for w, (p, samples) in sorted(windows.items()):
        real = observed[w][0]
        wt = samples["WT"][64:].sum(0)
        n = (real >= 0).sum(0)
        protected = (real == 1).sum(0)
        for tag, y in sorted(samples.items()):
            if tag == "WT":
                continue
            alt = y[64:].sum(0)
            keep = retained(p, tag, 5)
            for j, site in enumerate(p):
                yield dict(
                    edit=w + "-" + tag,
                    position=int(site),
                    retained=int(keep[j]),
                    draws=128,
                    wt=int(wt[j]),
                    alt=int(alt[j]),
                    delta=(int(alt[j]) - int(wt[j])) / 128,
                    original_rows=len(real),
                    known=int(n[j]),
                    protected=int(protected[j]),
                )


def render(rows):
    """Stable logical CSV. Verification ignores gzip compressor versions."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    if not fields:
        raise ValueError("Unexpected empty export")
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for r in rows:
        row = {}
        for key, x in r.items():
            if isinstance(x, (float, np.floating)):
                if not np.isfinite(x):
                    raise ValueError("Expected a finite estimate")
                x = format(x, ".10g")
            row[key] = x
        writer.writerow(row)
    return out.getvalue().encode("utf-8")


def export(tables, out, verify):
    found = set()
    for name, rows in sorted(tables.items()):
        output = out / (name + ".csv" + (".gz" if name in COMPRESS else ""))
        data = render(rows)
        if verify:
            old = output.read_bytes()
            if name in COMPRESS:
                old = gzip.decompress(old)
            if old != data:
                raise ValueError(f"Different replay of {output.name}")
        else:
            with output.open("xb") as f:
                f.write(gzip.compress(data, mtime=0) if name in COMPRESS else data)
        found.add(output.name)
    require(found == {p.name for p in out.iterdir()}, "Unexpected file in results")


def outputs():
    tables = panel()
    windows = load()
    obs = measured(windows)
    tables["distance"] = list(distance.comparisons(windows, obs, tails(windows)))
    tables["guards"] = list(distance.summarize(tables["distance"], tables["diagnosis"]))
    tables["positions"] = list(positions(windows, obs))
    tables["triage"] = decide(eligibility.archived(windows))
    tables["controls"] = list(controls.results(obs))
    base = [r for r in tables["rotations"] if r["guard"] == 5 and r["block"] == 1]
    tables["noise"] = list(stress(windows, base))
    for action, r in zip(tables["triage"], base, strict=True):
        require(
            action["edit"] == r["edit"]
            and ("defer" if action["decision"] == "audit" else action["decision"])
            == r["decision"],
            "Pilot-only and replay decisions differ",
        )
    return tables


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--out",
        type=Path,
        help="Write to a new directory instead of comparing saved tables",
    )
    args = cli.parse_args()
    if args.out and args.out.exists():
        cli.error("Use a new output directory")
    tables = outputs()
    if args.out:
        args.out.mkdir(parents=True)
    export(tables, args.out or OUT, not args.out)
    r = tables["summary"][0]
    print(
        f"{len(tables)} tables {'written' if args.out else 'verified'}. {r['pairs']:,} guarded edit–pair comparisons."
    )
    print(
        f"Both stages, same pair and direction. Quiet endpoints in {r['two_repeat_edits']} edits. Quiet full profile in {r['whole_repeat_edits']}."
    )
    print("All edit effects describe the saved model predictions.")


if __name__ == "__main__":
    main()
