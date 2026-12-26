"""Write a self-contained run from one declared source, using no inference."""

from contextlib import ExitStack
import csv
from dataclasses import asdict
import json

import numpy as np

from . import __version__
from .core import check
from .design import audit_summary, cost, plan
from . import network, observability, pairs, profiles, reference, store

SITES = "edit source position zone wt_protected wt_called wt_rows alt_protected alt_called alt_rows pair_grid group_grid edge_unknown pair_reason group_reason".split()
OUTSIDE = "edit source state version position definite called protected".split()


def comparison(w, tag, cfg, source, *, pilot=None, sensitivity=False):
    predicted = source == "predicted"
    matrix = w.predictions if predicted else w.measured
    n = min(len(matrix[k]) for k in ("WT", tag))
    section = slice(64, 192) if predicted else slice(None)
    arrays = [matrix[k][section] for k in ("WT", tag)]
    if predicted and n < 192:
        # Never compare 128 later WT draws to a partial pilot or vice versa.
        arrays = [x[:0] for x in arrays]
        section = slice(0, 0)
    sites, coverage, targets = observability.evidence(w, tag, arrays, cfg, source)
    info, detail = observability.annotate(w, tag, cfg, section, not predicted)
    if predicted and info["status"] == "no_rows":
        info["status"] = "few_draws"
    counted = pairs.summarize(w, tag, cfg, measured=not predicted)
    ref, alt = map(set, (w.positions["WT"], w.positions[tag]))
    status = (
        "matched" if ref == alt else ("shared_only" if cfg.shared else "grid_changed")
    )
    if (
        source == "measured"
        and len(arrays[0])
        and np.array_equal(*arrays)
        and ref == alt
    ):
        warning = "Identical measured matrices. Verify that the observations really came from different versions."
    else:
        warning = ""
    return (
        dict(
            edit=w.key(tag),
            window=w.name,
            version=tag,
            source=source,
            label=w.label,
            start=w.start,
            stop=w.stop,
            changes=w.edits[tag],
            window_changes=w.changes,
            grid=status,
            gained=sorted(map(int, alt - ref)),
            lost=sorted(map(int, ref - alt)),
            border=w.uncertain,
            warning=warning,
            input_rows=[len(matrix[k]) for k in ("WT", tag)],
            map=info,
            context=observability.context(
                w, tag, cfg, section, source, (pilot or {}).get("position")
            ),
            sensitivity=observability.sensitivity(w, tag, cfg, source, info)
            if sensitivity
            else [],
            pairs=counted.info,
            sites=sites,
            coverage=coverage,
            targets=targets,
        ),
        detail,
        counted.table,
    )


def score_record(r):
    s = r["pairs"]
    return dict(
        edit=r["edit"],
        source=r["source"],
        window=r["window"],
        version=r["version"],
        changes="|".join(map(str, r["changes"])),
        grid=r["grid"],
        lost=len(r["lost"]),
        gained=len(r["gained"]),
        supplied_wt=r["input_rows"][0],
        supplied_alt=r["input_rows"][1],
        wt=s["n_ref"],
        alt=s["n_alt"],
        pair_status=s["status"],
        group_status=r["map"]["status"],
        group_distance_min=r["map"].get("distance", {}).get("low"),
        group_distance_max=r["map"].get("distance", {}).get("high"),
        mask_min=r.get("stress", {}).get("all", {}).get("low"),
        mask_max=r.get("stress", {}).get("all", {}).get("high"),
        bracketed_min=r.get("stress", {}).get("bracketed", {}).get("low"),
        bracketed_max=r.get("stress", {}).get("bracketed", {}).get("high"),
        **{
            prefix + "_" + name: bound.get("flanks", {}).get(key)
            for prefix, bound in (
                ("group", r["map"].get("distance", {})),
                ("mask", r.get("stress", {}).get("all", {})),
                ("bracketed", r.get("stress", {}).get("bracketed", {})),
            )
            for name, key in (
                ("left_min", "left"),
                ("right_min", "right"),
                ("pairing_gain", "gain"),
                ("pairing_crosses_10", "crosses"),
            )
        },
        center=r["map"]["center"],
        targets=s["targets"],
        pairs=s["pairs"],
        co_read=s.get("jointly_read"),
        min_five=s.get("supported"),
        large=s["large"],
        quiet=s["quiet"],
        whole_quiet=s.get("whole_quiet"),
        pilot_repeated=s.get("pilot_repeated"),
        warning=r["warning"],
        confirmation=r.get("confirmation", {}).get("status"),
        **{
            key: r["map"].get("breakdown", {}).get(key)
            for key in ("shared", "total", "within", "remainder")
        },
        graph=r["graph"],
        counts=r["counts"],
    )


def write_pairs(path, table, source):
    from .thresholds import export

    with store.text_output(path) as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            pairs.MEASURED_COLUMNS if source == "measured" else pairs.PAIR_COLUMNS
        )
        # Chunking avoids materializing a Python list of every integer in large panels.
        for j in range(0, len(table), 4096):
            rows = table[j : j + 4096].tolist()
            if source == "measured":
                for row in rows:
                    if min(sum(row[2:6]), sum(row[6:10])) < 5:
                        row[13] = None
                    row[10:13] = [None] * 3
                    row[14:16] = [None] * 2
                    row.extend(export(row[2:6] + row[16:21], row[6:10] + row[21:26]))
            writer.writerows(rows)


class Outputs:
    def __init__(self, base, stack):
        self.base = base
        self.positions = stack.enter_context(
            store.csv_table(base / "sites.csv.gz", SITES)
        )
        self.profiles = stack.enter_context(
            store.csv_table(base / "profiles.csv.gz", profiles.COLUMNS)
        )
        self.outer = stack.enter_context(
            store.csv_table(base / "outside.csv.gz", OUTSIDE)
        )
        stream = stack.enter_context(store.text_output(base / "placements.csv.gz"))
        self.placements = csv.writer(stream, lineterminator="\n")
        self.placements.writerow(
            [
                "edit",
                "source",
                "version",
                "width",
                "first_start",
                "stop_start",
                "targets",
                "rows",
                "unread",
                "single",
                "several",
            ]
        )
        for directory in ("pairs", "networks"):
            (base / directory).mkdir()
        self.scores = []
        self.pair_evidence = []
        self.pair_repeat = []
        self.groups = []
        self.coverage = []
        self.targets = []
        self.context = []
        self.sensitivity = []
        self.confirmation = []

    def add(self, r, detail, table):
        common = dict(edit=r["edit"], source=r["source"])
        prefix = f"{len(self.scores) + 1:05d}"
        r["graph"] = f"networks/{prefix}.graphml"
        r["counts"] = f"pairs/{prefix}.csv.gz"
        write_pairs(self.base / r["counts"], table, r["source"])
        network.graph(self.base / r["graph"], r, table)
        self.scores.append(score_record(r))
        self.pair_evidence.extend(
            dict(common, **v) for v in r["pairs"].get("information", [])
        )
        self.pair_repeat.extend(dict(common, **v) for v in r["pairs"].get("repeat", []))
        self.context.extend(dict(common, **v) for v in r["context"])
        self.sensitivity.extend(dict(common, **v) for v in r["sensitivity"])
        if "confirmation" in r:
            out = r["confirmation"]
            for test in out["tests"] or [dict(status=out["status"])]:
                self.confirmation.append(
                    dict(
                        common,
                        **{
                            k: "|".join(map(str, v)) if k in ("wt", "alt") else v
                            for k, v in test.items()
                        },
                    )
                )
        for site in r["sites"]:
            row = dict(site)
            for s in ("wt", "alt"):
                row[s + "_protected"], row[s + "_called"], row[s + "_rows"] = row.pop(
                    s
                ) or (None, None, None)
            self.positions.writerow({**common, **row})
        self.profiles.writerows(profiles.rows(r))
        for group in r["map"]["groups"]:
            for version in ("wt", "alt"):
                self.groups.append(
                    dict(
                        common,
                        state=group["state"],
                        version=version,
                        **{k: v for k, v in group[version].items() if k != "profile"},
                    )
                )
        for d in detail:
            self.outer.writerow(dict(common, **d))
        for v in r["coverage"]:
            runs = v["runs"]
            if not runs:
                p = np.array(
                    [i["position"] for i in r["sites"] if i[v["version"]] is not None],
                    dtype=int,
                )
                runs = observability.tracks(
                    p, np.empty((0, len(p))), r["start"], r["stop"], v["width"]
                ).tolist()
            count = v["rows"]
            for start, stop, t, unread, one in runs:
                if not v["runs"]:
                    unread = count if t == 0 else 0
                    one = count if t == 1 else 0
                self.placements.writerow(
                    (
                        r["edit"],
                        r["source"],
                        v["version"],
                        v["width"],
                        start,
                        stop,
                        t,
                        count,
                        unread,
                        one,
                        count - unread - one,
                    )
                )
            self.coverage.append(
                dict(
                    edit=r["edit"],
                    **{k: value for k, value in v.items() if k != "runs"},
                )
            )
        self.targets.extend(dict(edit=r["edit"], **v) for v in r["targets"])

    def finish(self):
        for key in (
            "scores",
            "pair_evidence",
            "pair_repeat",
            "groups",
            "coverage",
            "targets",
            "context",
            "sensitivity",
            "confirmation",
        ):
            store.save_rows(self.base / (key + ".csv"), getattr(self, key))


def plan_record(blocks, cfg):
    decision = plan(blocks, cfg)
    return dict(
        format=store.FORMAT,
        version=__version__,
        settings=asdict(cfg),
        decisions=decision,
        cost=cost(decision) if decision else None,
    )


def compare_plan(location, design):
    store.verify(location)
    old = json.loads((location / "plan.json").read_text(encoding="utf-8"))
    if old["settings"]["mode"] == "predicted" and design["settings"]["mode"] == "both":
        old["settings"]["mode"] = "both"
    check(
        old == design,
        "Pilot changed. Check settings, versions, grids and first 64 rows",
    )


def run(
    blocks,
    cfg,
    out,
    *,
    pilot_only=False,
    resume=None,
    html=True,
    confirm=False,
    sensitivity=False,
):
    check(not pilot_only or cfg.mode != "measured", "Pilot needs predicted calls")
    check(
        not resume or (cfg.mode != "measured" and not pilot_only),
        "Only predicted follow-up can resume",
    )
    check(
        not confirm or (not pilot_only and cfg.mode == "both"),
        "--confirm requires run --source both and independent measured calls",
    )
    design = plan_record(blocks, cfg)
    lookup = {d["edit"]: d for d in design["decisions"]}
    if resume:
        compare_plan(resume, design)
    with store.transaction(out) as base:
        if design["decisions"]:
            (base / "plan.json").write_text(
                store.encode(design) + "\n", encoding="utf-8"
            )
            store.save_rows(base / "decisions.csv", design["decisions"])
        if pilot_only:
            return design
        report = dict(design, records=[], checked_against_plan=bool(resume))
        report.update(check_measurements=confirm, check_annotations=sensitivity)
        report["originals"] = reference.report(base, blocks, cfg)
        kinds = ("predicted", "measured") if cfg.mode == "both" else (cfg.mode,)
        checks = {}
        with ExitStack() as stack:
            tables = Outputs(base, stack)
            for w in blocks:
                for tag in sorted(w.edits):
                    for kind in kinds:
                        record, detail, pair_table = comparison(
                            w,
                            tag,
                            cfg,
                            kind,
                            pilot=lookup.get(w.key(tag)),
                            sensitivity=sensitivity,
                        )
                        if kind == "measured":
                            record["comparison_hash"] = w.comparison_hashes.get(
                                tag, w.sequence_hash
                            )
                        if confirm and kind == "measured":
                            from .confirmation import assess, QUESTIONS

                            record["confirmation"] = assess(
                                w, tag, cfg, len(QUESTIONS) * len(lookup)
                            )
                        if w.name in report["originals"]:
                            reference.attach(record, w, cfg)
                        tables.add(record, detail, pair_table)
                        report["records"].append(record)
                        if kind == "predicted":
                            flag = record["pairs"]["large"]
                            checks[w.key(tag)] = None if flag is None else bool(flag)
            tables.finish()
        network.combined(base / "groups.graphml", report["records"])
        if checks:
            report["audit"] = audit_summary(design["decisions"], checks)
            store.save_rows(base / "audit.csv", [report["audit"]])
            from . import changes

            changes.save(base, report, html)
            report["changes_map"] = bool(html)
        payload = store.encode(report)
        with store.text_output(base / "report.json.gz") as stream:
            stream.write(payload + "\n")
        if html:
            from .web import render

            (base / "report.html").write_text(render(payload), encoding="utf-8")
        return report
