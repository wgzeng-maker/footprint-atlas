"""Full panel analysis. All coordinates are zero based in the 2,048-base input."""

from collections import defaultdict
import numpy as np

from association import association, overview
from budget import comparison, rotations, robustness
from gates import gate, groups
from precision import count_bound, count_inputs, design
from limits import assessment, envelope, signed_lower
from motif import annotation, matrix
from pairs import (
    agreement_delta,
    cell_counts,
    count_pairs,
    CUTS,
    labels,
    max_directional,
    PRIMARY,
    retained,
    scan,
    splits,
    support,
    whole_rule,
)
from saved import NATIVE, load, measured, require, tails


def prefix(label, d):
    return {label + "_" + key: v for key, v in d.items()}


def priority(r):
    """Uses only pilot estimates to select a lead, before looking at later draws."""
    return (
        -r["pilot_whole"],
        -r["pilot_quiet"],
        -r["pilot_surplus"],
        -abs(r["pilot_agreement"]),
        r["edit"],
    )


def versions(edit, x, y, pos, slices, idx, observed, role, tail):
    pilot, a, b, check, pooled = slices
    i, j = pilot.ij[0][idx], pilot.ij[1][idx]
    sign = 1 if pilot.same[idx] >= 0 else -1
    common = dict(edit=edit, role=role, left=int(pos[i]), right=int(pos[j]), sign=sign)
    common.update(support(observed, i, j))
    sets = [
        ("pilot", pilot, x[:64], y[:64]),
        ("first", a, x[64:128], y[64:128]),
        ("second", b, x[128:], y[128:]),
        ("check", check, x[64:], y[64:]),
        ("pooled", pooled, x, y),
    ]
    if tail is not None:
        u, v = tail
        sets.append(("extra", scan(u, v, pilot.ij), u, v))
    for name, q, ref, alt in sets:
        wt = cell_counts(ref, i, j)
        edited = cell_counts(alt, i, j)
        d = agreement_delta(ref, alt, i, j)
        blocks = d.reshape(-1, 16).sum(1) * sign
        cells = {
            f"{allele}_{k}": int(n)
            for allele, z in (("wt", wt), ("alt", edited))
            for k, n in zip(("00", "01", "10", "11"), z, strict=True)
        }
        peak = int(np.argmax(np.abs(q.profile)))
        yield dict(
            **common,
            part=name,
            **q.summary(idx, sign),
            **cells,
            peak_at=int(pos[peak]),
            peak_delta=q.profile[peak] / q.n,
            gains=int((d > 0).sum()),
            losses=int((d < 0).sum()),
            positive_blocks=int((blocks > 0).sum()),
            negative_blocks=int((blocks < 0).sum()),
            blocks=len(blocks),
        )


def candidates(slices):
    """Keep exceptions from the exhaustive screen apart from pilot decisions."""
    pilot, a, b, check, pooled = slices
    flags = defaultdict(list)
    f, g = pilot.hits(False), check.hits(False)
    u, v = a.hits(False), b.hits(False)
    for test, mask in (
        ("repeat", (f != 0) & (f == g)),
        ("halves", (u != 0) & (u == v)),
        ("quiet_pilot", pilot.hits() != 0),
        ("quiet_check", check.hits() != 0),
        ("quiet_pooled", pooled.hits() != 0),
    ):
        for idx in np.flatnonzero(mask):
            flags[int(idx)].append(test)
    return flags


def inference(x, y, q, t, sign, start, tests):
    pilot, _, _, check, _ = q
    a, b = pilot.ij[0][t], pilot.ij[1][t]
    best = int(np.argmax(np.abs(pilot.profile)))
    direction = 1 if pilot.profile[best] >= 0 else -1
    u, v = x[64:], y[64:]
    signed = direction * (v[:, best].astype(int) - u[:, best])
    gains = max_directional(x[start:], y[start:], pilot.ij)
    out = envelope(x[start:], y[start:], gains, signed, tests)
    out.update(count_inputs(out, signed))
    out.update(assessment(u, v, a, b, sign, 0.05))
    out.update(prefix("panel", assessment(u, v, a, b, sign, 0.05 / tests)))
    out.update(prefix("one_per_block", assessment(u[::16], v[::16], a, b, sign, 0.05)))
    d = agreement_delta(u, v, a, b)
    rotated = agreement_delta(u, np.roll(v, len(v) // 2, axis=0), a, b)
    require(d.sum() == rotated.sum() == check.same[t], "Changed paired point estimate")
    out.update(
        paired_sd=d.std(ddof=1),
        rotated_sd=rotated.std(ddof=1),
        pilot_site_shift=pilot.profile[best] / 64,
        check_site_shift=check.profile[best] / 128,
    )
    return out


def classifier(x, y, tail, tests):
    predict = whole_rule(x, y)
    result = {}
    for label, u, v in [("check", x[64:], y[64:])] + (
        [("extra", *tail)] if tail is not None else []
    ):
        a, b = predict(u), predict(v)
        d = b - a
        result.update(
            prefix(
                label,
                dict(
                    n=len(a),
                    wt=int(a.sum()),
                    alt=int(b.sum()),
                    shift=d.mean(),
                    first=d[: len(d) // 2].mean(),
                    second=d[len(d) // 2 :].mean(),
                    gains=int((d > 0).sum()),
                    losses=int((d < 0).sum()),
                ),
            )
        )
        if label == "check":
            result["lower"] = signed_lower(d, 0.05 / tests)
    return result


def compare(window, edit, positions, wt, alt, observed, dna, pwm, more, tests, tables):
    key = window + "-" + edit
    base = dict(edit=key, window=window, changes=edit.count("+") + 1)
    selected = None
    for cut in CUTS:
        keep = retained(positions, edit, cut.guard)
        p = positions[keep]
        pair = wt[:, keep], alt[:, keep]
        co, calls = labels(p, np.concatenate(pair, axis=0), cut)
        _, meas = labels(p, observed[:, keep], cut)
        common = dict(**base, annotation=cut.label, retained=len(p), features=len(co))
        if len(co) < 2:
            tables["cuts"].append(dict(**common, status="unresolved"))
            continue
        x, y = calls[:192], calls[192:]
        q = splits(x, y, pair if cut.width else None)
        pilot, a, b, check, pooled = q
        idx = pilot.best()
        i, j = pilot.ij[0][idx], pilot.ij[1][idx]
        sign = 1 if pilot.same[idx] >= 0 else -1
        row = dict(
            **common, status="ok", left=int(co[i]), right=int(co[j]), direction=sign
        )
        for name, s in (("pilot", pilot), ("check", check)):
            row.update(prefix(name, s.summary(idx, sign)))
        row.update(count_pairs(co, *q))
        row.update(
            consistent_halves=int(
                a.summary(idx, sign)["whole"] and b.summary(idx, sign)["whole"]
            ),
            seen=int(((meas[:, i] >= 0) & (meas[:, j] >= 0)).sum()),
            measured=len(meas),
        )
        if not cut.width:
            tables["rotations"].extend(rotations(key, x, y, p, q, cut.guard))
            if cut == PRIMARY:
                selected = (int(co[i]), int(co[j]))
            same = np.isin(selected, co).all()
            row["retains_main_pair"] = int(same)
            if same:
                ai, bi = np.searchsorted(co, selected)
                loc = int(np.flatnonzero((pilot.ij[0] == ai) & (pilot.ij[1] == bi))[0])
                row["fixed_check"] = check.same[loc] / check.n
        tables["cuts"].append(row)
        if cut != PRIMARY:
            continue
        tail = None if more is None else (more[0][:, keep], more[1][:, keep])
        tables["chosen"].extend(
            versions(key, x, y, p, q, idx, meas, "pilot_choice", tail)
        )
        for candidate, roles in sorted(candidates(q).items()):
            tables["exceptions"].extend(
                versions(key, x, y, p, q, candidate, meas, "|".join(roles), tail)
            )
        start = 48 if (window, "WT") in NATIVE or (window, edit) in NATIVE else 0
        summary = inference(x, y, q, idx, sign, start, tests)
        peak = int(np.argmax(abs(pilot.profile)))
        top = int(np.argmax(abs(check.profile)))
        tables["limits"].append(dict(**base, **summary, pilot_site=int(p[peak])))
        tables["classifier"].append(dict(**base, **classifier(x, y, tail, tests)))
        tables["gates"].append(gate(key, p, q, tail, tables["classifier"][-1]))
        association(key, p, x, y, meas, tables["gates"][-1], tail, tables)
        brief = dict(
            **base,
            sites=len(positions),
            retained=len(p),
            pairs=row["pairs"],
            left=row["left"],
            right=row["right"],
            pilot_mean=row["pilot_mean"],
            check_mean=row["check_mean"],
            pilot_peak=row["pilot_peak"],
            check_peak=row["check_peak"],
            peak_position=int(p[top]),
            peak_delta=check.profile[top] / 128,
            pilot_agreement=row["pilot_agreement"],
            check_agreement=row["check_agreement"],
            pilot_surplus=row["pilot_surplus"],
            pilot_quiet=row["pilot_quiet"],
            pilot_whole=row["pilot_whole"],
            check_quiet=row["check_quiet"],
            check_whole=row["check_whole"],
            check_two=row["check_two"],
            repeat_pairs=row["two_repeat"],
            hidden_pairs=row["whole_repeat"],
            check_any=row["whole_check"],
            three_pairs=row["two_three"],
            extra_draws=0 if tail is None else len(tail[0]),
            certified=summary["certified"],
            excluded=summary["excluded"],
            **annotation(dna, edit, pwm),
        )
        tables["primary"].append(brief)


def tally(rows):
    for cut in CUTS:
        for group in ("all", "R1", "R2", "W1", "W2"):
            subset = [
                r
                for r in rows
                if r["annotation"] == cut.label
                and (group == "all" or r["window"][0] + str(r["changes"]) == group)
            ]
            kept = [r for r in subset if r["status"] == "ok"]
            total = dict(
                annotation=cut.label,
                panel=group,
                edits=len(subset),
                available=len(kept),
                windows=len({r["window"] for r in kept}),
            )
            for field in (
                "features",
                "pairs",
                "separated",
                "check_quiet",
                "check_mean_quiet",
                "pilot_two",
                "pilot_whole",
                "check_two",
                "check_whole",
                "consistent_halves",
            ):
                total[field] = sum(r[field] for r in kept)
            for field in (
                "mean_only",
                *(
                    f"{k}_{phase}"
                    for k in ("two", "whole")
                    for phase in (
                        "pilot",
                        "check",
                        "pooled",
                        "repeat",
                        "halves",
                        "three",
                        "far_repeat",
                        "far_three",
                        "four_repeat",
                    )
                ),
            ):
                good = [r for r in kept if r[field]]
                total[field + "_pairs"] = sum(r[field] for r in good)
                total[field + "_edits"] = len(good)
                total[field + "_windows"] = len({r["window"] for r in good})
            yield total


def panel():
    panels = load()
    extra = tails(panels)
    originals = measured(panels)
    tests = sum(len(z) - 1 for p, z in panels.values())
    pwm = matrix()
    tables = defaultdict(list)
    for window, (p, z) in sorted(panels.items()):
        observed, dna = originals[window]
        for t, alt in sorted(z.items()):
            if t != "WT":
                compare(
                    window,
                    t,
                    p,
                    z["WT"],
                    alt,
                    observed,
                    dna,
                    pwm,
                    extra.get((window, t)),
                    tests,
                    tables,
                )
    require(len(tables["primary"]) == tests == 790, "Short primary screen")
    for rank, row in enumerate(sorted(tables["primary"], key=priority), 1):
        row["pilot_rank"] = rank
    tables["summary"] = list(tally(tables["cuts"]))
    tables["count"] = [count_bound(tables["limits"])]
    tables["design"] = list(design())
    tables["gates_summary"] = list(groups(tables["gates"]))
    tables["budget"] = list(comparison(tables))
    tables["stability"] = list(robustness(tables["rotations"]))
    tables["forecast_summary"] = list(overview(tables["forecasts"]))
    return tables
