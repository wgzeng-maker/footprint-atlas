"""Read reports and trace individual comparisons with the standard library."""

from collections import Counter
import csv
import gzip
import json
from pathlib import Path

from .store import read_report, verify
from . import profiles, cooccurrence, pair_evidence


def overview(report):
    plan = report.get("decisions", [])
    if plan:
        n = Counter(r["decision"] for r in plan)
        print(f"PREDICTION PILOT   {len(plan):,} edits, first 64 draws")
        print(
            "   ".join(
                f"{k} {n[k]}" for k in ("priority", "audit", "defer", "unresolved")
            )
        )
        cost = report["cost"]
        print(
            f"Budget with reference reuse   {cost['pilot_rows']:,} initial + {cost['extra_rows']:,} proposed follow-up rows"
        )
        print("Budget only. No model queries made.")
    records = report.get("records", [])
    outcomes = {r["edit"]: r["pairs"] for r in records if r["source"] == "predicted"}
    if outcomes:
        flags = {k for k, r in outcomes.items() if r["large"]}
        priority = {r["edit"] for r in plan if r["decision"] == "priority"}
        tested = sum(r["status"] == "scored" for r in outcomes.values())
        print(
            f"PREDICTIONS   {tested:,} checked, {len(outcomes) - tested:,} unresolved on pairs"
        )
        print(
            f"{len(flags):,} flagged in both later batches. {len(flags & priority):,} on the priority list."
        )
        print(
            "Flags describe the saved predictions. They are not experimental validation."
        )
        fixed = [v for r in outcomes.values() for v in r.get("repeat", [])]
        if fixed:
            print("Separate check of one pair per measure, fixed in the first 64 draws")
            print("Measure                 Picked   Repeated   Needed pairs twice")
            for k, label in zip(
                pair_evidence.EVENTS, pair_evidence.LABELS, strict=True
            ):
                counts = Counter(v["outcome"] for v in fixed if v["metric"] == k)
                selected = counts.total() - counts["none"]
                print(
                    f"{label:<23} {selected:6} {counts['linked'] + counts['repeated']:10} {counts['linked']:20}"
                )
        a = report["audit"]
        if a["pool"]:
            print(
                f"Audit   {a['sample']} of {a['pool']} outside the priority list, {a['missing']} unavailable."
            )
            print(
                f"95% audit range   {a['low']} to {a['high']} flags among those {a['pool']}."
            )
            print(
                f"Actual results on hand   {a['known_hits']} flags there, {a['remaining_unknown']} unchecked."
            )
    measurements = [r for r in records if r["source"] == "measured"]
    if measurements:
        print(
            f"MEASUREMENTS   {len(measurements)} contrasts. {sum(r['pairs']['status'] == 'scored' for r in measurements)} with joint coverage."
        )
        print("Ranges allow all completions of absent calls. Sampling error remains.")
    if report.get("check_measurements"):
        rows = [t for r in measurements for t in r["confirmation"]["tests"]]
        print(
            f"INDEPENDENT CHECK   {sum(t['status'] == 'tested' for t in rows)} informative of {3 * len(measurements)} planned. {sum(t['passes'] for t in rows)} passed correction."
        )
        print("Conditional on independent, exchangeable measured molecules.")


def bounds(low, high, *, delta=False):
    if low is None:
        return "--"

    def show(a):
        return f"{100 * a:+.1f}" if delta else f"{100 * a:.1f}%"

    return (
        show(low) if abs(low - high) < 1e-12 else show(low) + " to " + show(high)
    ) + (" pp" if delta else "")


def line(label, part):
    return "{}   {:>10}   {:>18}".format(
        label,
        bounds(part["definite"] / part["n"], part["possible"] / part["n"]),
        bounds(part["outside_low"], part["outside_high"]),
    )


def pair(base, row, positions):
    a, b = sorted(positions)
    filename = row["counts"]
    if Path(filename).parts != ("pairs", Path(filename).name):
        raise ValueError("Invalid ledger path")
    with gzip.open(base / filename, "rt", encoding="utf-8", newline="") as f:
        hit = next(
            (
                r
                for r in csv.DictReader(f)
                if int(r["left"]) == a and int(r["right"]) == b
            ),
            None,
        )
    if hit is None:
        return None
    meta = row["pairs"]
    print(f"PAIR   {a} and {b}   0 accessible, 1 protected")
    print("           00     01     10     11    missing     agreement")
    for key, n in (("wt", meta["n_ref"]), ("alt", meta["n_alt"])):
        vals = [int(hit[key + k]) for k in ("00", "01", "10", "11")]
        same = vals[0] + vals[3]
        missing = n - sum(vals)
        print(
            f"{key:5}  "
            + " ".join(f"{v:6}" for v in vals)
            + f"   {missing:6}     "
            + bounds(same / n, (same + missing) / n)
        )
    if row["source"] == "predicted":
        print("Change in agreement   pilot, later A, later B")
        print(
            "   ".join(
                f"{100 * int(hit[col]) / 64:+.2f} pp"
                for col in ("pilot_delta", "later_a_delta", "later_b_delta")
            )
        )
        print(
            f"Repeated later   {bool(int(hit['large']))}    Quiet-endpoint flag   {bool(int(hit['quiet_endpoints']))}"
        )
    elif not hit["large"]:
        print("Unresolved. Fewer than five joint readings in at least one version.")
    else:
        print(
            "Measured difference clears the missingness check   "
            + str(bool(int(hit["large"])))
        )
    prediction = row["source"] == "predicted"
    kind = "draw" if prediction else "read"
    print(f"Among two {kind}s differing at both sites, how often are both")
    print(f"protected positions on the same {kind}? Ranges allow missing calls.")
    tables = []
    for key, n in (("wt", meta["n_ref"]), ("alt", meta["n_alt"])):
        fixed = [int(hit[key + k]) for k in cooccurrence.COMPLETE]
        if all(key + k in hit for k in cooccurrence.PARTIAL):
            extra = [int(hit[key + k]) for k in cooccurrence.PARTIAL]
        elif sum(fixed) == n:
            extra = [0] * 5
        else:
            print(
                f"{key:5}  This older file lacks partial counts. Rebuild to see limits."
            )
            continue
        if sum(fixed) + sum(extra) != n:
            raise ValueError("Partial counts do not match the number of observations.")
        result = cooccurrence.limits(fixed + extra)
        tables.append(fixed + extra)
        print(f"{key:5}  {cooccurrence.display(result, prediction=prediction)}")
    print(f"Comparisons reuse {kind}s. This summary does not identify bound proteins.")
    if len(tables) == 2:
        pair_evidence.display(*tables)
        from .thresholds import display as describe_shifts

        describe_shifts(*tables)
    return hit


def fixed_pairs(rows):
    def change(v):
        return "  -- " if v is None else f"{100 * v:+5.1f}"

    labels = {
        "few": "small group",
        "direction": "sign failed",
        "smaller": "below cutoff",
        "repeated": "repeated",
        "linked": "paired twice",
    }
    print(f"Pilot picks   cutoff {rows[0]['points']} pp, three blocks of 64")
    print("Measure               Positions      Pilot     B     C    Outcome")
    for z, tag in zip(rows, pair_evidence.LABELS, strict=True):
        if z["outcome"] == "none":
            print(f"{tag:<21} no pilot pick")
            continue
        pair = str(z["left"]) + " / " + str(z["right"])
        deltas = " ".join(change(z[u + "_delta"]) for u in ("pilot", "second", "third"))
        print(f"{tag:<21} {pair:<14} {deltas}    {labels[z['outcome']]}")
        if "pilot_keep" in z:
            print(
                "  Pairs needed beyond site totals, pilot / B / C    "
                + " / ".join(
                    z[k + "_keep"] or "few" for k in ("pilot", "second", "third")
                )
            )
    print("Paired twice means both checks required links to establish the cutoff.")
    print("Repeated means at least one check could use the site totals alone.")


def detail(base, r, config, positions=None):
    print(f"{r['edit']}   {r['source'].upper()}   {r['label']}")
    print(
        f"Grid {r['grid']}   {len(r['lost'])} lost, {len(r['gained'])} gained. Edit at "
        + ", ".join(map(str, r["changes"]))
    )
    if r["warning"]:
        print("Attention   " + r["warning"])
    s = r["pairs"]
    print(f"{s['pairs']:,} pairs checked   {s['status']}")
    if s["large"] is not None:
        if r["source"] == "predicted":
            print(
                f"{s['large']} repeated in the later batches. {s['quiet']} passed the separate quiet-endpoint rule."
            )
        else:
            print(f"{s['large']} retained a difference allowing for missing calls.")
    if s.get("repeat"):
        fixed_pairs(s["repeat"])
    h = r["map"]
    print(
        f"Groups   {h['status']}   {h['left']} left, {h['right']} right, {h['outside']} outside"
    )
    if h["groups"]:
        print(
            f"High (H) starts at {config['threshold']}% protected. L means below this."
        )
        print("Group      Frequency     Outside protection")
        for g in h["groups"]:
            for k in ("wt", "alt"):
                print(line(g["state"] + " " + k, g[k]))
    if r["targets"]:
        for z in r["targets"]:
            print(
                f"{z['label']} {z['version']}   {z['targets']} sites, {z['unread']}/{z['rows']} rows without a call, {z['status']}"
            )
    else:
        for z in r["coverage"]:
            if z["width"] == 15:
                print(
                    f"{z['version']} gap   {z['gap']} bases. 15-base spans without a target   {z['zero']}/{z['placements']}"
                )
    if positions is None and s["examples"]:
        ex = s["examples"][0]
        positions = [ex["left"], ex["right"]]
    if positions is not None and pair(base, r, positions) is None:
        print("No comparable row for this pair.")
        for at in positions:
            explain_site(r, at)
    if h.get("breakdown"):
        v = h["breakdown"]
        print(
            f"Outside change   {v['total'] * 100:+.1f} pp overall. On {v['shared'] * 100:.1f}% supported common share,"
        )
        print(
            f"   {v['within'] * 100:+.1f} pp within groups. Remaining proportions contribute {v['remainder'] * 100:+.1f} pp."
        )
    if r.get("context"):
        print("At the site chosen in the pilot and nearby   alternative minus original")
        print("Distance     Sites   Change in protection")
        for item in r["context"]:
            label = (
                "position " + str(item["focus"])
                if item["distance"] == "site"
                else item["distance"] + " bp"
            )
            print(
                f"{label:<15}{item['sites']:>3}   {bounds(item['low'], item['high'], delta=True)}"
            )
    if r.get("sensitivity"):
        print("Change one setting at a time   largest group share difference")
        print("Guard   Radius   High      Group     Change")
        for t in r["sensitivity"]:
            label = t["largest"] or ("tie" if t["status"] == "complete" else "--")
            print(
                f"{t['guard']:>4}    {t['radius']:>5}    {t['threshold']:>3}%      {label:<7}   {bounds(t['low'], t['high'], delta=True)}   {t['status']}"
            )
    if r.get("confirmation"):
        result = r["confirmation"]
        print("Pilot nominations checked on measurements   " + result["status"])
        for t in result["tests"]:
            coord = str(t["left"]) + (
                " / " + str(t["right"]) if t["right"] is not None else ""
            )
            tail = (
                f"adjusted p {t['adjusted']:.4g}"
                if t["adjusted"] is not None
                else t["status"]
            )
            print(f"   {t['question']:<12} {coord:<14} {tail}")
    if "distance" in h:
        low, high = (h["distance"][k] for k in ("low", "high"))
        print("Overall group difference (total variation)   " + bounds(low, high))
        show_flanks(h["distance"])
    if r.get("stress"):
        print("Sensitivity to missing calls   predicted group difference")
        for label, key in (
            ("All original masks", "all"),
            ("Calls beyond both flanks", "bracketed"),
        ):
            if key in r["stress"]:
                t = r["stress"][key]
                print(f"   {label} ({t['masks']})    {bounds(t['low'], t['high'])}")
                show_flanks(t)
        print("Assumes the original missing-call patterns apply to both sequences.")
        print(
            "Ranges cover unknown labels only. Selecting rows can change the population."
        )
    print("Binding identity and event order are unknown.")


def show_flanks(d):
    if f := d.get("flanks"):
        print(
            f"      Minimum by side   left {100 * f['left']:.1f} pp, right {100 * f['right']:.1f} pp."
            f" Keeping the two labels paired adds {100 * f['gain']:.1f} pp."
        )
        if f["crosses"]:
            print(
                "      Only the four groups reach 10 points. Neither side alone does."
            )


def explain_site(r, at):
    if not r["start"] <= at < r["stop"]:
        print(f"Position {at} is outside the output window.")
        return
    v = next((s for s in r["sites"] if s["position"] == at), None)
    if v is None:
        print(
            f"Position {at}   "
            + (
                "Unknown edge context"
                if at in r["border"]
                else "No assay target on either version"
            )
        )
        return
    print(
        f"Position {at}   {v['zone']}   pairs {v['pair_reason']}   groups {v['group_reason']}"
    )
    for version in ("wt", "alt"):
        c = v[version]
        print(
            f"   {version}   "
            + (f"{c[0]} protected / {c[1]} called on {c[2]} rows" if c else "No target")
        )


def explain_span(r, span):
    start, stop = span
    if not r["start"] <= start < stop <= r["stop"]:
        raise ValueError("Choose [start, stop) inside the reported window")
    track = [v for v in r["coverage"] if v["width"] == stop - start]
    if not track:
        raise ValueError(
            "Choose a width of 15, 30, 50 or 147 bases. For custom intervals use run --targets."
        )
    print(
        f"Footprint placement   [{start}, {stop})   independent of the grouping filter"
    )
    for z in track:
        n = z["rows"]
        if z["runs"]:
            _, _, k, zero, one = next(y for y in z["runs"] if y[0] <= start < y[1])
        else:
            k = sum(
                1
                for s in r["sites"]
                if s[z["version"]] is not None and start <= s["position"] < stop
            )
            zero, one = n * int(k == 0), n * int(k == 1)
        print(
            f"   {z['version']}   {k} targets. Rows with no readings {zero}, one {one}, multiple {n - zero - one}."
        )
    print("These are measurement opportunities. Protein identity remains uncertain.")


def original_support(base, r, original, site, positions, span, group):
    """Separate observations on the original from predictions on both versions."""
    if r["source"] != "predicted" or not original:
        return
    n = original["rows"]
    info = original["assignment"]
    print(f"MEASURED ORIGINAL ONLY   {n} rows. This check cannot verify an edit.")
    if group and "groups" in info and r["map"]["groups"]:
        matched = next(g for g in info["groups"] if g["state"] == group)
        print(
            f"   {group}   {matched['definite']} definite, {matched['possible']} possible."
        )
    if site is not None:
        for p, z, m in original["sites"]:
            if p == site:
                print(f"   Position {p}   {z} protected / {m} called, {n - m} unknown.")
    if span:
        a, b = span
        track = next(v for v in original["coverage"] if v["width"] == b - a)
        k = sum(a <= p < b for p, _, _ in original["sites"])
        zero, one = n * int(k == 0), n * int(k == 1)
        if track["runs"]:
            _, _, _, zero, one = next(t for t in track["runs"] if t[0] <= a < t[1])
        print(
            f"   Span   {zero} with no reading, {one} with one, {n - zero - one} with multiple."
        )
    if positions:
        a, b = sorted(positions)
        filename = original["counts"]
        if Path(filename).parts != ("original", Path(filename).name):
            raise ValueError("Invalid original counts path")
        with gzip.open(base / filename, "rt", encoding="utf-8", newline="") as stream:
            row = next(
                (
                    v
                    for v in csv.DictReader(stream)
                    if int(v["left"]) == a and int(v["right"]) == b
                ),
                None,
            )
        if row:
            cells = [int(row["n" + k]) for k in ("00", "01", "10", "11")]
            print(
                f"   Pair {a} and {b}   {sum(cells)} co-read, {cells[0] + cells[3]} agree, {n - sum(cells)} unknown."
            )
            sites = {p: (m - z, z) for p, z, m in original["sites"]}
            left, right = sites[a], sites[b]
            aa, ab, ba, bb = cells
            partial = [
                left[0] - aa - ab,
                left[1] - ba - bb,
                right[0] - aa - ba,
                right[1] - ab - bb,
            ]
            counts = cells + partial + [n - sum(cells) - sum(partial)]
            estimate = cooccurrence.limits(counts)
            print(
                "   Both protected on one read among comparisons differing at both sites"
            )
            print("   " + cooccurrence.display(estimate))
        else:
            print("   No measured original pair at those coordinates.")
    if (
        not (group or site is not None or span or positions)
        and r["map"]["groups"]
        and "resolved" in info
    ):
        print(
            f"   {info['resolved']} rows have a unique group, {n - info['resolved']} have several possibilities."
        )
        if "later_gap" in info:
            distance = info["later_gap"]["distance"]
            print(
                f"   Original prediction vs measured shares   minimum gap {100 * distance:.3g} pp."
            )


def window_summary(report, window, source):
    matching = [
        r
        for r in report["records"]
        if r["window"].lower() == window.lower()
        and (not source or r["source"] == source)
    ]
    if not matching:
        raise ValueError("Window or source unavailable")
    ranks = {x["edit"]: x.get("rank") for x in report["decisions"]}
    print("Window " + window + "   position pairs and the largest group share shift")
    print("Rank   Edit                  Source      Large  Quiet   Group / change")
    for r in sorted(
        matching, key=lambda r: (ranks.get(r["edit"]) or 10**12, r["edit"])
    ):
        changes = []
        for g in r["map"]["groups"]:
            x, y = g["wt"], g["alt"]
            low = y["definite"] / y["n"] - x["possible"] / x["n"]
            high = y["possible"] / y["n"] - x["definite"] / x["n"]
            if low > 1e-12 or high < -1e-12:
                changes.append(
                    (
                        min(abs(low), abs(high)),
                        g["state"] + " " + bounds(low, high, delta=True),
                    )
                )
        biggest = (
            max(changes, key=lambda t: t[0])[1]
            if changes
            else ("no fixed shift" if r["map"]["groups"] else r["map"]["status"])
        )

        def val(v):
            return "--" if v is None else str(v)

        print(
            f"{val(ranks.get(r['edit'])):>4}   {r['edit']:<21} {r['source']:<10} {val(r['pairs']['large']):>6} {val(r['pairs']['quiet']):>6}   {biggest}"
        )


def group_profile(record, state, position=None):
    """Display every position or explain one group-specific coordinate."""
    group = next((s for s in record["map"]["groups"] if s["state"] == state), None)
    if not group:
        print(f"Group {state} unresolved   {record['map']['status']}")
        return
    print(f"Group {state}   left and right, H high protection and L low")
    print(
        f"Definite members   original {group['wt']['definite']}, alternative {group['alt']['definite']}"
    )
    print("Left and right positions help define this group. Outside positions do not.")
    print("Bounds cover missing calls only. -- means fewer than five definite members.")
    print("  Site  Zone       Original         Alternative     Change in protection")
    shown = False
    for row in profiles.rows(record, state):
        if position is not None and position != row["position"]:
            continue
        shown = True
        wt = bounds(row["wt_low"], row["wt_high"])
        alt = bounds(row["alt_low"], row["alt_high"])
        change = bounds(row["change_low"], row["change_high"], delta=True)
        print(f"{row['position']:>6}  {row['zone']:<8}  {wt:<15}  {alt:<15} {change}")
        if position is not None:
            for name in ("wt", "alt"):
                k = row[name + "_protected"]
                m = row[name + "_called"]
                n = row[name + "_definite"]
                print(
                    f"  {name:<3}   {k} protected of {m} called in {n} definite members"
                )
    if not shown:
        print("Site outside the group grid.")
        explain_site(record, position)


def show(
    base,
    edit=None,
    positions=None,
    source=None,
    *,
    site=None,
    span=None,
    window=None,
    group=None,
):
    if group and (not edit or positions or window or span):
        raise ValueError("Use --group with one edit and optionally --site")
    verify(base)
    if not (base / "report.json.gz").is_file():
        if edit or positions or source or site is not None or span or window:
            raise ValueError(
                "This is a pilot only. See decisions.csv for per-edit scores."
            )
        overview(json.loads((base / "plan.json").read_text(encoding="utf-8")))
        return
    report = read_report(base)
    if window:
        if edit or positions or site is not None or span:
            raise ValueError("Choose a window or a single edit")
        return window_summary(report, window, source)
    if not edit:
        if positions or source or site is not None or span:
            raise ValueError("Give an edit to request a pair or source")
        overview(report)
        return
    matches = [
        r
        for r in report["records"]
        if r["edit"].lower() == edit.lower() and (not source or r["source"] == source)
    ]
    if not matches:
        raise ValueError("No matching edit and source. See scores.csv")
    for match in matches:
        if group:
            print(match["edit"] + "   " + match["source"].upper())
            group_profile(match, group, site)
        elif site is None and not span:
            detail(base, match, report["settings"], positions)
        else:
            print(match["edit"] + "   " + match["source"].upper())
            if site is not None:
                explain_site(match, site)
            if span:
                explain_span(match, span)
            if positions:
                pair(base, match, positions)
        original_support(
            base,
            match,
            report.get("originals", {}).get(match["window"]),
            site,
            positions,
            span,
            group,
        )
