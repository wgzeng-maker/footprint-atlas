"""Freeze a small prediction budget. Never generate predictions or spend money."""

from collections import Counter
from pathlib import Path
import json

from . import store

FORMAT = "footprint-atlas/budget/1"


def add(commands):
    p = commands.add_parser(
        "budget",
        allow_abbrev=False,
        help="Plan a draw budget from 16 predictions, follow up, or replay a saved screen.",
        description="Rank single substitutions by their largest site change. Plan only by default. No model is run.",
    )
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--archive", action="store_true", help="Stored mouse model predictions"
    )
    g.add_argument(
        "--input", type=Path, help="Aligned prediction JSON or native SMFNet v2 HDF5"
    )
    p.add_argument("--map", type=Path, help="Native HDF5 label TSV")
    p.add_argument(
        "--panel",
        choices=("R", "W"),
        help="Archive only. Dense R windows (default) or sparse W windows",
    )
    p.add_argument(
        "--unit",
        choices=("edit", "base"),
        help="Advance individual edits (default) or complete bases for a letter map",
    )
    p.add_argument(
        "--percent",
        type=int,
        help="Maximum percentage of full cost, 1 to 100 (default 75)",
    )
    p.add_argument(
        "--audit",
        type=int,
        help="Uniformly sample this many deferred units inside the cap (default 0)",
    )
    p.add_argument("--seed", type=int, help="Audit seed (default 8129)")
    p.add_argument(
        "--guard",
        type=int,
        help="Exclude sites up to this distance in bases (default 5). Use -1 to keep all",
    )
    p.add_argument(
        "--shared",
        action="store_true",
        default=None,
        help="Allow changed grids with a shared-site comparison",
    )
    stage = p.add_mutually_exclusive_group()
    stage.add_argument(
        "--resume", type=Path, help="Verified plan. Score priority and audit units only"
    )
    stage.add_argument(
        "--replay",
        action="store_true",
        help="Retrospective evaluation. Score deferred units as well",
    )
    p.add_argument(
        "--out", type=Path, help="New directory for a reusable plan or a checked report"
    )


def read(path):
    store.verify(path)
    doc = json.loads((path / "budget.json").read_text(encoding="utf-8"))
    if doc.get("format") != FORMAT:
        raise ValueError("Not a budget report")
    return doc


def display(doc, edit=None, window=None):
    p = doc["plan"]
    opt, cost = p["options"], p["cost"]
    selected = [
        r
        for r in p["records"]
        if (not edit or r["edit"] == edit) and (not window or r["window"] == window)
    ]
    if not selected:
        raise ValueError("No single substitution matches that request")
    kind = {"edit": "Individual edit screen", "base": "Whole-base letter comparison"}[
        opt["unit"]
    ]
    phase = {
        "plan": "Pilot plan",
        "replay": "Retrospective replay",
        "resume": "Funded follow-up",
    }[doc["stage"]]
    print(f"{phase}    {kind}    {opt['panel']}")
    if edit or window:
        evidence = {t["edit"]: t for t in doc.get("checks", [])}
        for row in selected:
            x = row["edit"]
            if row["reason"]:
                print(f"{x:<20} unresolved    {row['reason']}")
                continue
            print(
                f"{x:<20} {row['decision']:<9} rank {row['rank']:>4}   largest change {row['peak16']}/16 at {row['position']}"
            )
            if x in evidence:
                z = evidence[x]
                if z["check"] != "complete":
                    print("  Later check    " + z["check"])
                elif z["pair10"]:
                    print(
                        f"  Flag at {z['left']} / {z['right']}    {z['first']:+}/64 and {z['second']:+}/64 agree relative to original"
                    )
                else:
                    print("  No pair reached the cutoff in both later batches.")
        return
    print(
        f"{cost['advanced']:,} of {cost['substitutions']:,} single edits advance    {cost['unresolved']:,} unresolved    {cost['skipped_multiple']:,} multibase versions set aside"
    )
    print(
        f"{cost['priority']:,} priority units and {cost['audited']:,} audit units    Unit = {opt['unit']}"
    )
    print(
        f"{cost['pilot']:,} trial + {cost['follow']:,} follow-up = {cost['total']:,} planned draws    Cap {cost['cap']:,}    Full {cost['full']:,}"
    )
    if cost["unresolved"]:
        print(
            "The planned baseline charges every supplied version, including unresolved ones."
        )
    groups = [z for z in doc["bases"] if z["substitutions"] >= 2]
    span = Counter(z["coverage"] for z in groups)
    print(
        f"All alternatives funded at {span['full']:,} of {len(groups):,} bases with multiple replacements. Partial at {span['partial']:,}."
    )
    if opt["unit"] == "edit":
        print(
            "This plan checks changes from the original. Use --unit base for a complete letter map at selected bases."
        )
    if doc["stage"] == "plan":
        print(
            "Only the first 16 predictions per version entered the plan. No later outcomes scored."
        )
        if not cost["audited"]:
            print("No audit requested. Missed flags remain unknown.")
    else:
        print(
            "Later checks    Two blocks of 64 predictions, at least ten percentage points in the same direction"
        )
        for k, title in [
            ("pair10", "Pair agreement"),
            ("within_bc", "Within group, B selects"),
            ("within_cb", "Within group, C selects"),
        ]:
            yes = Counter(r["decision"] for r in doc["checks"] if r.get(k))
            found = yes["priority"] + yes["audit"]
            later = (
                f"    {yes['defer']:,} deferred flags"
                if doc["stage"] == "replay"
                else ""
            )
            print(f"  {title:<27} {found:>4,} funded flags" + later)
        n = sum(r["check"] not in ("complete", "withheld") for r in doc["checks"])
        print(
            f"  {n:,} unresolved checks. Deferred outcomes count only in a retrospective replay."
        )
        if opt["unit"] == "base":
            n = sum(
                z.get("result") == "repeated" and z["coverage"] == "full"
                for z in groups
            )
            msg = f"    {n} repeated comparisons with full funding"
            if doc["stage"] == "replay":
                msg += f"    {sum(z.get('result') == 'repeated' and z['coverage'] != 'full' for z in groups)} deferred"
            print("Letter pairs" + msg)
        if cost["audited"]:
            a = doc["audits"][0]
            print(
                f"Audit of {a['sample']} of {a['pool']} nonpriority units    {a['audited_hits']} flagged    {a['missing']} missing"
            )
            print(
                f"  Pair flags in those {a['pool']} units    exact 95% range {a['low']} to {a['high']} under uniform auditing"
            )
            if opt["unit"] == "base":
                z = doc["audits"][-1]
                print(
                    f"  Repeating letter contrasts in the same pool    separate 95% range {z['low']} to {z['high']}"
                )
    print("Simulation results only. The command runs no model.")


def dump(stage, doc, network):
    with store.text_output(stage / "budget.json") as f:
        f.write(store.encode(doc) + "\n")
    store.save_rows(stage / "decisions.csv", doc["plan"]["records"])
    store.save_rows(stage / "bases.csv", doc["bases"])
    with store.csv_table(
        stage / "followup.csv",
        ["window", "version", "reason", "already", "additional", "target"],
    ) as f:
        f.writerows(doc["followup"])
    if doc.get("checks"):
        store.save_rows(stage / "checks.csv", doc["checks"])
        store.save_rows(stage / "audit.csv", doc["audits"])
    if network:
        from .letter_report import dump as emit

        with store.transaction(stage / "letters") as folder:
            emit(folder, network)
        store.verify(stage / "letters")


def run(args):
    from . import data, budget
    from .core import check

    if args.out:
        check(
            not args.out.exists() and not args.out.is_symlink(),
            "Choose a new output directory",
        )
    source = (
        "archive"
        if args.archive
        else "native"
        if args.input.suffix.lower() in (".h5", ".hdf5")
        else "json"
    )
    check((source == "native") == bool(args.map), "Supply --map for native HDF5 only")
    check(args.archive or not args.panel, "--panel applies only to --archive")
    old = None
    opts = {}
    if args.resume:
        old = read(args.resume)
        check(old["stage"] == "plan", "Resume an original pilot plan")
        opts.update(old["plan"]["options"])
        check((opts["panel"] != "input") == bool(args.archive), "Input kind changed")
    for k in budget.Options.__dataclass_fields__:
        if getattr(args, k) is not None:
            opts[k] = getattr(args, k)
    opts.setdefault("panel", "R" if args.archive else "input")
    cfg = budget.Options(**opts)
    blocks = data.checked(
        data.files(source, args.input, args.map, "predicted"), "predicted"
    )
    if args.archive:
        blocks = [w for w in blocks if w.name.startswith(cfg.panel)]
    plan = budget.plan(blocks, cfg)
    network = lookup = None
    doc = dict(
        format=FORMAT,
        plan=plan,
        followup=list(budget.assignments(plan)),
        stage="plan"
        if not old and not args.replay
        else "replay"
        if args.replay
        else "resume",
    )
    if old:
        check(
            old["plan"] == plan,
            "Pilot changed. Check sequences, versions, grids, settings and the first 16 predictions",
        )
    if doc["stage"] != "plan":
        doc["checks"] = budget.evaluate(blocks, plan, args.replay)
        doc["audits"] = budget.audits(plan, doc["checks"])
        if cfg.unit == "base":
            network, lookup = budget.letter_map(blocks, plan, args.replay)
            doc["audits"].append(budget.letter_audit(plan, lookup))
    doc["bases"] = list(budget.bases(plan, lookup))
    display(doc)
    if args.out:
        with store.transaction(args.out) as stage:
            dump(stage, doc, network)
            if "checks" in doc:
                from . import compact_scan, compact_report

                compact_report.save(
                    stage / "compact", compact_scan.screen(blocks, plan=plan)
                )
        store.verify(args.out)
        print("Saved and verified", args.out)
        if network:
            print("Funded letter map", args.out / "letters" / "explore.html")
        if "checks" in doc:
            print("Funded readout network", args.out / "compact" / "network.html")
