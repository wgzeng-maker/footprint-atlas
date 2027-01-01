"""Short terminal review of Footprint Atlas. Only the standard library is needed."""

import argparse
import csv
from pathlib import Path
from statistics import mean

BASE = Path(__file__).resolve().parent


def read(name, folder="fiber"):
    with (BASE / folder / "results" / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def targets():
    print("MEASURED    Could the assay label the exact base that differs?")
    print("Both means that each DNA version has a potential target on one strand.")
    print("The outcome uses only other positions more than 32 bases away.\n")
    print("Opportunity    Regions   Direction agreement across read orientations")
    results = read("targets")
    for row in results:
        if row["opportunity"] == "neither_minus_any":
            continue
        decision = {
            "insufficient": "Too few regions",
            "agreement": "Evidence in aggregate",
            "unclear": "Unclear",
        }[row["decision"]]
        print(f"  {row['opportunity']:<11} {row['used']:>6}   {decision}")
    print("\nOnly four regions lacked a target on both versions. No direct comparison")
    print("of that group with the other 79 was made. Keep those candidates in scope.")
    print(
        "In the first mouse screen all 66 substitutions of a readable C were excluded."
    )
    print("The mouse assay has different labeling chemistry.")
    c = read("opportunity", "field")[-1]
    print(
        f"\nAdditional human set   {c['left']} without a target, {c['right']} with a target."
    )
    print(
        f"Difference in spatial agreement   {10000 * float(c['mean']):+.2f} squared points"
    )
    print(
        f"95% interval                      {10000 * float(c['lower']):+.2f} to {10000 * float(c['upper']):+.2f}"
    )
    print("These data give no clear reason to skip an unreadable position.")


def human():
    return [r for r in read("coverage") if r["split"] == "test"]


def primary():
    return {r["contrast"]: r for r in read("test") if r["setting"] == "primary"}


def profiles():
    for title, name, field in [
        ("Initial", "specificity", "metric"),
        ("New", "holdout", "contrast"),
    ]:
        values = {r[field]: r for r in read(name) if r["setting"] == "all"}
        yield title, values


def sites():
    print("HUMAN    Which version carries the protected call when two reads differ?")
    print("Only shared targets more than 32 bases from the DNA difference.")
    print("The control predicts one shift for the whole region. SMFNet varies by site.")
    print("                          Correct guesses         Gain in log probability")
    print("Panel          Regions   SMFNet   Control       Mean         95% interval")
    for title, v in profiles():
        z = v["far_log_vs_constant"]
        print(
            f"  {title:<13} {z['regions']:>4}      {float(v['far_accuracy']['mean']):.1%}"
            f"    {float(v['far_constant_accuracy']['mean']):.1%}     "
            f"{float(z['mean']):+.6f}  [{float(z['lower']):+.6f}, {float(z['upper']):+.6f}]"
        )
    print("Each region counts equally. The score also considers confidence.")
    print("Only the new panel used this comparison as its primary test.")
    print("Both panels come from the same GM12878 experiment.")


def outcome(r):
    if float(r["lower"]) > 0:
        return "Improved"
    if float(r["upper"]) < 0:
        return "Worse"
    return "Unclear"


def validation():
    from field.figure import three

    regions = [r for r in read("regions", "field") if r["status"] == "scored"]
    cuts = read("cuts", "field")[0]
    n = sum(int(x["matched"]) for x in regions)
    print("MEASURED HUMAN DNA    Would a shortlist miss a local change?")
    print(f"{len(regions)} regions, {n:,} molecules, one GM12878 study.")
    print(
        f"Two ranking rules chose {cuts['slots']} each and agreed on {cuts['common_with_pairs']}."
    )
    print("Neither rule clearly beat random selection on the regional check.")
    print("\nSingle sites that passed on separate molecules")
    print("Counts are protected / called. A lower rank comes first.\n")
    print("Region    Original   Alternative     Site rank   Pair rank    Kept by")
    for key, a, b, site, pair in three():
        left, right = (f"{h}/{m}" for h, m in (a, b))
        which = ("neither", "one", "both")[
            sum(k <= int(cuts["slots"]) for k in (site, pair))
        ]
        print(
            f"{key:<9} {left:>8}      {right:>8}          {site:>3}         {pair:>3}    {which}"
        )
    print("\nThe two lists would both have missed the local difference in 7-14.")
    print("No nominated pair passed the correction. Most association tests")
    print("could not reach the threshold with the available counts.")
    print("\nA second assay had too few usable fragments in all three regions.")
    print("These natural differences cannot validate edited mouse predictions.")
    print("Use ranking to order the review. Keep the other candidates available.")


def summary():
    print("FOOTPRINT ATLAS    Single-molecule protection patterns\n")
    trials = read("default/edits", "variants")
    considered = sum(r["status"] == "usable" for r in trials)
    print("How much does the choice of rule matter?")
    print(
        "  A rule using up to two sites flagged 19 simulated edits. One site found 17."
    )
    print("  Try python3 -S review.py order R01-G922C --pair 882 956")
    print("\nWhat could the measurements resolve?")
    print("  In 236 human regions, only three balanced choices could pass the test.")
    print(
        "  No extra three-site change passed. Try python3 -S review.py resolution 8-20"
    )
    print("\nDoes a third position help?")
    print("  Slightly on measured original DNA after calibration.")
    print("  None of the 742 three-site edit choices passed both simulation tests.")
    print(
        "  Try python3 -S review.py triples or python3 -S review.py quartets W22-G850C"
    )
    print("\nWhich changes need single-molecule information?")
    print("  In the main example, the predicted group rate falls from 65% to 57%.")
    print("  The same two edited averages also allow a rise to 73%.")
    print("  Try python3 -S review.py within R02-G1404T --joint 1768")
    print("  Check the separate strain experiment with python3 -S review.py versions")
    print("\nOriginal screen of single and double edits")
    print(
        f"  {len(trials)} screened. {considered} with enough sites for the default map, "
        f"{len(trials) - considered} unresolved."
    )
    print("  Try python3 -S review.py hidden to see which changes a screen can miss.")
    print("  No edited molecules in this study were experimentally measured.")
    print("\nHuman forecast benchmark")
    groups = list(profiles())
    n = sum(
        int(r["matched"])
        for r in human() + read("holdout_coverage")
        if r["pass"] == "1"
    )
    print(f"  {n:,} molecules from two sets of regions in one cell line.")
    v = groups[1][1]
    print("  New regions    Correct guesses when the two versions disagree at one site")
    print(
        f"    SMFNet {float(v['far_accuracy']['mean']):.1%}    One prediction per region {float(v['far_constant_accuracy']['mean']):.1%}"
    )
    print(
        f"  Added value for hidden marks on one molecule    {outcome(primary()['matched_shared'])}"
    )
    print("\nWhat to keep in a map")
    print("  Keep the actual protection percentages alongside the high/low labels.")
    print("  A spatial rule learned from human reads helped in mouse background")
    print("  regions. Its benefit in active mouse regions remains unclear.")
    print("\nMeasured shortlist check on 236 additional human regions")
    print("  Three single-site differences passed. Both lists would miss one.")
    print("  Use the ranks to organize review. Keep lower-ranked edits available.")
    print("\nTry one view")
    print("  python3 -S review.py masks              Check what the assay can see")
    print("  python3 -S review.py validation         Check the shortlist")
    print("  python3 -S review.py edit R01-G922T     Simulated change")
    print("  python3 -S review.py edit R01-G922T --group HH --site 534")
    print("  python3 -S review.py pattern 1-30       Measured patterns")
    print("  python3 -S review.py detail             What the labels lose")


def detail():
    print("MEASURED    Does keeping percentages alongside high/low labels help?")
    print(
        "The rule learns from a separate set of regions. No SMFNet prediction enters."
    )
    print("Error in placement after removing each molecule's average error.\n")
    print("Set        Distance    Labels    Both     Reduction   Regions improved")
    stats = read("pool")
    for dist in ("128", "256"):
        for panel in ("initial", "new"):
            group = {
                r["metric"]: r
                for r in stats
                if r["panel"] == panel and r["beyond"] == dist
            }
            a, b = [float(group[t + "_shape"]["mean"]) for t in ("labels", "both")]
            z = group["detail_gain_shape"]
            print(
                f"  {panel:<9} >{dist}     {a:.5f}  {b:.5f}     {1 - b / a:.2%}          {z['positive']}/{z['regions']}"
            )
    print("\nStricter check    Same labels and exactly the same total in the flanks.")
    print(
        "The rule predicts a difference between these molecules, using left vs right."
    )
    for r in read("matched"):
        if r["subset"] == "all":
            print(
                f"  {r['panel']:<10}  {r['pairs']} pairs   Error reduction {float(r['mean']) / float(r['baseline']):+.2%}   {outcome(r)}"
            )
    print("\nTransfer of that rule to mouse DNA. Intervals are in squared error units.")
    for r in read("summary", "transfer"):
        if r["mode"] == "complete":
            print(
                f"  {r['group']:<11}  {int(r['scored']):,} pairs  {float(r['gain']) / float(r['baseline']):+.2%}   "
                f"[{float(r['lower']):+.4f}, {float(r['upper']):+.4f}]"
            )
    print("Different assays and filters. No inference about binding order or protein.")


def screening():
    print("SIMULATION    Can we pick one edit cheaply?")
    print("Rank single substitutions within each window from the first 64 draws.")
    print(
        "Check with the next 128. A win beats the average candidate in that window.\n"
    )
    print(
        "Family  Windows    Goal      Average-site wins    Later best    Pattern-based wins"
    )
    for r in read("priority", "variants"):
        if r["guard"] != "5":
            continue
        (match,) = (
            u
            for u in read("default/ranking", "variants")
            if u["panel"] == r["panel"]
            and u["target"] == r["target"]
            and u["reference"] == "average"
        )
        print(
            f"  {r['panel']}       {r['windows']:>3}     {r['target']:<10}        {r['wins']:>3}              {r['later_first']:>3}                {match['wins']:>3}"
        )
    print("Later best counts how often the average-site choice ranked first later.")
    print("Pattern-based wins use the goal itself to pick an edit. Goals differ.")
    print("R has many more options per window. Doubles do not enter this test.")
    print("\nDoes a position change differently in two groups?")
    (row,) = (
        r
        for r in read("detail_summary", "variants")
        if (r["guard"], r["panel"], r["metric"]) == ("5", "W", "shape_gain")
    )
    print(
        f"  Raw prediction beat zero in {row['positive']} of {row['windows']} W windows."
    )
    (adj,) = (
        r
        for r in read("shrink", "variants")
        if (r["guard"], r["test"]) == ("5", "combined")
    )
    print(
        f"  With a scale learned on the other chromosome, error fell by {float(adj['relative']):.2%}."
    )
    print(f"  Change in squared error favoring the rule    {float(adj['gain']):+.7f}")
    print(
        f"  95% interval    [{float(adj['lower']):+.7f}, {float(adj['upper']):+.7f}]    {outcome(adj)}"
    )
    print("This checks repeatability of saved predictions. No edited DNA was measured.")


def groups_table(group):
    from fiber.networks import STATES, inner

    print("  Left / right    Original   Edited    Change      Outside group mean (SD)")
    for r in group:
        print(
            f"  {STATES[r['state']]:<14}   {float(r['p_ref']):>6.1%}   {float(r['p_alt']):>6.1%}"
            f"   {-100 * float(r['delta']):+z5.1f} pp     {inner(r['outer_ref']):>5} ({inner(r['sd_ref'])}) to {inner(r['outer_alt']):>5} ({inner(r['sd_alt'])})"
        )


def own_edit(key, directory, parser):
    from fiber.networks import REASONS

    def entries(name):
        with (directory / (name + ".csv")).open(newline="", encoding="utf-8") as f:
            return [r for r in csv.DictReader(f) if r["region"] == key]

    try:
        records = entries("edits")
        if len(records) != 1:
            parser.error("Choose one region code from this run's edits.csv")
        m = records[0]
        print(f"{m['source']}    {m['region']}    {m['status']}")
        print(f"Original    {m['sites']} sites    {m['original_rows']} draws")
        print(f"Edited      {m['edited_sites']} sites    {m['edited_rows']} draws")
        print(
            f"Center {m['center']}    Radius {m['radius']}    High at {m['threshold']}%    Buffer {m['guard']}"
        )
        if m["reason"]:
            print(REASONS[m["reason"]])
        else:
            print(
                f"Positions used    left {m['left']}   right {m['right']}   outer left {m['outer_left']}   outer right {m['outer_right']}"
            )
            groups_table(entries("patterns"))
            print(
                "128 later draws per version. pp = percentage points, edited minus original."
            )
            print(
                "Outside = protection beyond the flanks for that group. -- means fewer than 5."
            )
            print(
                "SD is the spread across draws. It does not measure biological uncertainty."
            )
        print("\nPossible placements with no target inside")
        print("Length      Original      Edited    After filter")
        opportunities = entries("visibility")
        for width in dict.fromkeys(r["width"] for r in opportunities):
            cells = {
                r["grid"]: int(r["zero"]) / int(r["placements"])
                for r in opportunities
                if r["width"] == width and int(r["placements"])
            }
            print(
                f"{width:>5}   "
                + "".join(
                    (f"{cells[col]:.1%}" if col in cells else "--").rjust(13)
                    for col in ("original", "edited", "comparison")
                )
            )
        print("Coverage alone cannot give the fraction of detected binding events.")
    except (OSError, KeyError, ValueError) as exc:
        parser.error(f"Expected results from variants/scan.py --out. {exc}")


def edit(key, parser):
    print("SIMULATION    Two versions of the same mouse sequence under SMFNet")
    for folder, label in [
        ("default", "Five-base buffer"),
        ("full", "All prediction sites"),
    ]:
        rows = [r for r in read(folder + "/edits", "variants") if r["region"] == key]
        if not rows:
            parser.error("Choose a code from 'python3 -S review.py shortlist R01'.")
        m = rows[0]
        print(f"\n{key}    {label}    {m['retained']} of {m['sites']} sites retained")
        print(
            f"  Center {m['center']}    Radius {m['radius']}    High = at least {m['threshold']}% protected"
        )
        print(
            f"  Positions     left {m['left']}    right {m['right']}    outer left {m['outer_left']}    outer right {m['outer_right']}"
        )
        if m["status"] != "usable":
            print(
                "  Unresolved. Each flank and the combined outer region need five sites."
            )
            continue
        groups_table(
            [r for r in read(folder + "/patterns", "variants") if r["region"] == key]
        )
        for x in read("additional", "variants"):
            if (
                x["region"] == key
                and x["guard"] == m["guard"]
                and x["radius"] == "192"
                and x["threshold"] == "50"
                and x["batch"] == "additional"
            ):
                print(
                    f"  High/high in {x['n']} later draws per version    {int(x['ref_hh']) / int(x['n']):.1%} to {int(x['alt_hh']) / int(x['n']):.1%}"
                )
    print(
        "\n128 draws per version in each table. pp = percentage points, edited minus original."
    )
    print(
        "Outside = mean protection beyond both flanks. -- means fewer than five draws."
    )
    print("SD measures spread across draws. Changing the buffer changes the grouping.")


def shortlist(key, parser):
    rows = [r for r in read("default/edits", "variants") if r["window"] == key]
    if not rows:
        parser.error("Use one window from R00 to R09 or W00 to W99.")
    print(f"SMFNet    {key}     Rows ranked by site averages in the first 64 draws")
    if rows[0]["status"] != "usable":
        print(
            "Default window unresolved. Use the edit view for a guard sensitivity check."
        )
    print("Edit code                  Site score     Later pattern     Later within")
    rows.sort(
        key=lambda r: (
            int(r["changes"]),
            -float(r["screen_profile"] or 0),
            r["version"],
        )
    )
    for r in rows:
        numbers = (
            "".join(
                f"{float(r[k]):>17.7f}"
                for k in ("screen_profile", "check_pattern", "check_within")
            )
            if r["status"] == "usable"
            else "   unresolved"
        )
        print(f"  {r['region']:<21} {numbers}")
    print("Double edits are shown last. Only single edits enter the comparison.")
    print("Later = 128 other draws. Scores have different scales. Negative values")
    print("can arise when the two halves disagree. They do not give effect direction.")


def performance():
    print("HUMAN    Predicting hidden calls on paired molecules")
    print("Positive favors matching the DNA. Units are log probability per read pair.")
    print("Control                              Mean gain          95% interval")
    for name, k in [
        ("Uniform over assignments", "matched_uniform"),
        ("Spacing only", "matched_distance"),
        ("Shared forecast", "matched_shared"),
        ("Wrong DNA version", "matched_swap"),
    ]:
        r = primary()[k]
        print(
            f"  {name:<32}{float(r['mean']):+10.5f}   [{float(r['lower']):+.5f}, {float(r['upper']):+.5f}]"
        )
    print("Each region carries equal weight. All intervals resample whole regions.")
    print("\nDNA-only ranking    Do the top quarter show larger measured changes?")
    print("Corrected squared difference minus the rest, with whole-region intervals.")
    for r in read("remove_first"):
        print(
            f"  {r['panel']:<8} {'Without first' if int(r['omit_rank_one']) else 'All':<16}"
            f"{float(r['difference']):+.7f}    [{float(r['lower']):+.7f}, {float(r['upper']):+.7f}]"
        )


def resolution():
    print("HUMAN    Does finer resolution improve the prediction of site frequencies?")
    print("Gain over the coarser level, in millionths of squared frequency error.")
    print("A positive gain means that keeping the extra detail reduced error.\n")
    print("Detail added                        Initial (99%)              New (99%)")
    labels = {
        "1024": "Overall protection",
        "256": "256-base bins",
        "64": "64-base bins",
        "16": "16-base bins",
        "1": "Individual measured positions",
        "total": "All levels combined",
    }

    def cell(r):
        a, b, c = [float(r[k]) * 1e6 for k in ("mean", "lower99", "upper99")]
        return f"{a:+5.1f} [{b:+6.1f}, {c:+7.1f}]"

    for r, t in zip(read("scales"), read("holdout_scales"), strict=True):
        if r["metric"] == "gain":
            print(f"  {labels[r['width']]:<30} {cell(r)}   {cell(t)}")
    print("\nThis view describes site frequencies. It cannot identify a protein.")


def coverage():
    print("GM12878    Which regions could be interpreted?")
    print(
        "Panel    Region  Matched   Smaller    Min tag   Sites   Median calls   Included"
    )
    for r in human() + read("holdout_coverage"):
        print(
            f"{'Initial' if 'split' in r else 'New':<8} {r['region']:<7} {r['matched']:>5}     {r['smaller_group']:>4}   {float(r['min_agreement']):>7.1%}"
            f"  {r['targets']:>6}        {r['median_calls']:>6}          {'yes' if int(r['pass']) else 'no'}"
        )
    print("\nSmaller = reads on the less sampled DNA version.")
    print("Min tag = lower agreement rate between DNA base and label.")
    print("Sites and calls exclude the focal base and ten neighbors per side.")


def region_results():
    second = {(r["region"], r["method"]): r for r in read("precision")}
    expanded = {}
    for r in read("regional") + read("radius"):
        k = r["region"]
        test = r["method"]
        item = second.get((k, test), r)
        if "precision" in item:
            label = {
                "below": "yes",
                "above": "-",
                "uncertain": "?",
                "unresolved": "NA",
            }[item["precision"]]
        else:
            label = {"flag": "yes", "inconclusive": "-", "unresolved": "NA"}[
                item["status"]
            ]
        expanded.setdefault(k, {})[test] = (label, r)
    return expanded


def regions():
    print("GM12878    Exploratory leads from whole molecules")
    print("yes = flagged    - = inconclusive    ? = numerical limit    NA = unresolved")
    print(
        "Panel   Region   Reads  Sites   SMFNet  Linear  Amount   Shape   Local   Sides"
    )
    for k, group in region_results().items():
        r = group["smfnet"][1]
        cells = "".join(
            f"{group[t][0]:>8}"
            for t in ("smfnet", "distance", "amount", "shape", "local", "asymmetry")
        )
        print(f"{r['panel']:<8}{k:<8} {r['reads']:>4}  {r['complete']:>5} {cells}")
    print("Sites have calls on every retained molecule beyond 32 bases.")
    print("Linear and Local use distance alone. Sides compares equal distances.")
    print("See fiber/README.md for cutoffs and numerical rechecks.")


def region(key, parser):
    results = region_results()
    if key not in results:
        parser.error("Choose a scored region from 'python3 -S review.py regions'.")
    group = results[key]
    r = group["smfnet"][1]
    print(f"GM12878    {key}    {r['panel']} panel    {r['reads']} molecules")
    print(f"Used {r['complete']} of {r['targets']} shared targets beyond 32 bases.")
    print("Positive = more protection on reference. Negative = more on alternative.")
    print("Each line covers 64 bases. Each # represents about four percentage points.")
    print("                                 Protection difference      Measured")
    print("Offsets (bases)    Sites used    SMFNet   Measured   -40       0       +40")
    for b in read("blocks"):
        if b["region"] != key:
            continue
        start, end = int(b["start"]), int(b["stop"]) - 1
        label = f"{start:+4d} to {end:+4d}"
        support = f"{b['complete']}/{b['targets']}"
        if not b["observed"]:
            print(f"  {label:<15}   {support:>6}     unresolved")
            continue
        value = float(b["observed"]) * 100
        width = min(10, int(abs(value) / 4 + 0.5))
        bar = (
            ("#" * width if value < 0 else "").rjust(10)
            + "|"
            + ("#" * width if value > 0 else "")
        )
        print(
            f"  {label:<15}   {support:>6}     {100 * float(b['predicted']):+6.1f}     {value:+6.1f}     {bar}"
        )
        if end == -1:
            print(
                "  ... DNA difference at 0. The interval from -32 through +32 is excluded."
            )
    print("\nExploratory screen across whole regions. No separate test per line.")
    labels = [
        "SMFNet",
        "Linear distance",
        "Amount",
        "Shape",
        "Flexible distance",
        "Left vs right",
    ]
    for i, method in enumerate(
        ("smfnet", "distance", "amount", "shape", "local", "asymmetry")
    ):
        code, info = group[method]
        state = {
            "yes": "flag",
            "-": "unclear",
            "?": "precision limit",
            "NA": "unresolved",
        }[code]
        if method == "local" and info.get("radius"):
            state += f" ({info['radius']} bases)"
        print(
            f"  {labels[i]:<19} {state}",
            end="\n" if i % 2 else " " * (max(1, 19 - len(state))),
        )
    print("Both DNA versions occur naturally. No experimental edit was made.")


def activation():
    print("1  Can early TF clustering improve a promoter forecast?")
    print("   Measured reporter samples. Predict 8 hours using the 2-hour state.")
    print("   Mean absolute error in percentage points. Smaller is better.\n")
    print("                    Site baseline   Add clustering   Mean-TF equation")
    scores = {
        (x["panel"], x["model"]): float(x["mae_pp"])
        for x in read("scores", "activation")
    }
    for name, label in [("main", "Main study"), ("control", "Other samples")]:
        values = (
            scores[name, method] for method in ("baseline", "cluster", "constant")
        )
        print(
            f"   {label:<17}" + "".join(f"{x:>9.2f}        " for x in values).rstrip()
        )
    print("\n   Clustering worsened both forecasts. Each line covers the same")
    print("   21 designs measured twice. Activity is a promoter footprint call.")
    print("   No individual molecule was followed through time.")


def expression():
    print("2  Can we tell which group a DNA molecule came from?")
    print("   A separate study sorted cells by expression. Each comparison")
    print("   ranks one On row against one Off row at the same dose.\n")
    print("       Motif   |===|   |===|   |===|   |===|   |===|   |===|   |===|")
    print("       Edges   o   o   o   o   o   o   o   o   o   o   o   o   o   o")
    print("     Between        ++      ++      ++      ++      ++      +++")
    print("   Schematic. Each o or + is one position that can carry a mark.\n")
    gaps = [r for r in read("gaps_dedup", "expression") if r["on"] == r["off"]]
    wide = [
        r for r in read("all_pairs_dedup", "expression") if r["assay"] == "reporter"
    ]
    counts = [
        r
        for r in read("regions", "expression")
        if r["assay"] == "reporter" and r["mode"] == "dedup" and r["on"] == r["off"]
    ]
    print("   Chance is 50%. Higher means the On row tends to rank first.")
    for title, data, field in (
        ("14 motif positions and their total", gaps, "baseline_auc"),
        ("Add all 91 pairs among those 14", gaps, "full_auc"),
        ("Add one count between motifs instead", gaps, "gaps_baseline_auc"),
        ("Just three counts, edges / between / outside", counts, "three_auc"),
        ("All 53 positions and count effects", wide, "baseline_auc"),
        ("Add all 1,378 pairs across the region", wide, "paired_auc"),
    ):
        print(f"   {title:<44} {mean(float(x[field]) for x in data):5.1%}")
    print("\n   The three-count model uses 14 edge, 13 intervening and 26 outer")
    print("   positions. The whole study uses one reporter and two replicates.")
    print("   The dose comparison below checks a different question.")
    print()
    dose()


def dose():
    print("3  Does the direction hold when the drug dose changes?")
    print("   Average marks between motifs, out of 13. All samples use the")
    print("   same mix of total and motif-edge counts. This is descriptive.\n")
    data = [
        r
        for r in read("standardized", "expression")
        if r["assay"] == "reporter" and r["mode"] == "dedup"
    ]
    values = {(r["rep"], r["sort"], r["dose"]): float(r["between"]) for r in data}
    print("   Doxycycline (ng/mL)       2       3       4       5")
    for rep in ("1", "2"):
        for label in ("ON", "OFF"):
            title = f"Replicate {rep}  {label.title()}"
            nums = "".join(f"{values[rep, label, d]:8.2f}" for d in "2345")
            print(f"   {title:<19}{nums}")
    print(
        f"\n   The common mix covers {float(data[0]['overlap']):.0%} of each library by weight."
    )
    print("   Read one column. On is higher at the same dose.")
    print("   Read across. On at 2 is lower than Off at 4 or 5 in both repeats.")


def challenge():
    print("4  Can the same model rank On above Off when doses differ?")
    print("   Low is 2 ng/mL. High is 4 or 5. Each model saw neither test")
    print("   dose nor the test replicate. The same scores enter all four columns.\n")
    data = {
        (r["area"], r["contrast"]): float(r["paired_auc"])
        for r in read("transfer_summary", "expression")
        if r["mode"] == "dedup"
    }
    print("                      On low     On high    On low     On high")
    print("                      Off low    Off high   Off high   Off low")
    for area, title in (
        ("whole", "All 53 sites"),
        ("without_promoter", "Omit first 11"),
        ("promoter", "First 11 only"),
        ("spike", "Control DNA"),
    ):
        vals = "".join(
            f"{data[area, c]:<11.1%}"
            for c in ("both_low", "both_high", "low_on", "low_off")
        )
        print(f"   {title:<19}{vals}".rstrip())
    print("\n   These rankings use all pairs in each region. Chance is 50%.")
    print("   Each column averages four comparisons sharing the same samples.")
    print("   When On got less drug, the 53-site model's probabilities scored")
    print("   worse than giving each read an even chance of coming from On.")
    print()
    print("   Which of the first 11 positions carried a signal?")
    print("   The mapped promoter covers only three. Compare their ranking")
    print("   to the average over every trio drawn from the other eight.")
    print("   Here On got less drug. The model uses counts and positions.")
    print()
    print("                             Mapped three    Neighbor trios")
    scores = read("location_triples", "expression")
    for mode, title in (("dedup", "Deduplicated"), ("full", "All rows")):
        selected = [x for x in scores if x["mode"] == mode and x["on"] != x["off"]]
        ranks = [
            mean(float(x[k]) for x in selected)
            for k in ("mapped_auc", "outside_mean_auc")
        ]
        print(f"   {title:<25} {ranks[0]:>8.1%}        {ranks[1]:>8.1%}")
    print("\n   These weak differences belong to one reporter. A footprint")
    print("   alone cannot tell us why a cell expressed the gene.")


def study_rows(table, folder="mixtures", **criteria):
    return [
        r
        for r in read(table, folder)
        if all(r[k] == str(v) for k, v in criteria.items())
    ]


def timing():
    print("MEASURED    Can we tell a 2-hour sample from a 48-hour sample?")
    print("One selected seven-site reporter. Each time has equal odds.")
    print("The TF column uses the best possible lookup in these tables.")
    print("The promoter column guesses late if the promoter looks active.\n")
    print("  Replicate    TF layout    Promoter     Lead in points")
    key = dict(series="main", design="b1_7sites", early=120, late=2880)
    for r in study_rows("guess", view="layout", **key):
        print(
            f"      {r['test']}          {float(r['pattern']):5.1%}       "
            f"{float(r['promoter']):5.1%}       {100 * float(r['advantage']):+5.1f}"
        )
    (r,) = study_rows("response_means", series="main", view="layout", train=1, test=2)
    (omit,) = study_rows(
        "sensitivity", view="layout", mode="omit_background", value="b1"
    )
    print("\nAcross 12 designs and 7 times we allowed a separate, fixed activity")
    print("probability for every TF layout on each design. The average worst")
    print(
        f"error is at least {100 * float(r['held']):.1f} points in replicate 2. Leaving out this"
    )
    print(
        f"background reduces that bound to {100 * float(omit['held']):.1f} points. Both labels are inferred.\n"
    )
    print("Direct marks on the same design, using the main read mapping")
    print("  Replicate   Motif edges   Promoter     Lead in points")
    for r in study_rows("time_edges", method="gapped", cut=2, view="both", **key):
        print(
            f"      {r['rep']}          {float(r['edges']):5.1%}       "
            f"{float(r['core']):5.1%}       {100 * float(r['advantage']):+5.1f}"
        )
    print("\nA different test using seven pairs of edge marks and three promoter")
    print("marks on complete reads lost that lead. The promoter marks still")
    print("changed. These snapshots cannot tell us when a molecule switched.")


def matched():
    print("MEASURED    Does the promoter change when the edge pattern agrees?")
    print("Two batches of the same seven-motif DNA. One dot per motif.")
    print("A * means both edges were unmarked. A . means at least one mark.")
    print()
    for name, pattern in (("2 hours", "1101111"), ("48 hours", "1111101")):
        print(
            f"  {name:<10}  {' '.join('*' if x == '1' else '.' for x in pattern)}     {pattern.count('1')} unmarked"
        )
    key = dict(series="main", design="b1_7sites", rep=2)
    (r,) = study_rows("compression", method="gapped", coarse="count", **key)
    print(
        f"\n{1 - float(r['retained']):.0%} of count matches differ in position in this example."
    )
    print("Complete reads, second replicate, primary mapping.")
    print("\nSmallest possible late minus early change in the percentage of")
    print("promoters with at least two marks. Each cell brackets that")
    print("minimum with a lower limit and an attainable example.")
    print("  Match on                  2 to 48 h            2 to 24 h")
    for view, name in (
        ("count", "Count unmarked"),
        ("both", "Which are unmarked"),
        ("individual", "All edge calls"),
    ):
        fields = []
        for s in ("main", "control"):
            (z,) = study_rows("consistent_summary", series=s, view=view, exclude=0)
            fields.append(
                f"{100 * float(z['lowest']):+6.2f} to {100 * float(z['reachable']):+6.2f}"
            )
        print(f"  {name:<22} {fields[0]}    {fields[1]}")
    print("Two replicates, two mappings each. Different cells match different")
    print("molecules. These limits only allow missing calls to vary.")
    (r,) = study_rows("stability", method="relaxed", view="individual", **key)
    print(
        f"\nIn one 48-hour comparison, changing {int(r['flips_example'])} carefully chosen promoter"
    )
    print(
        f"marks out of {int(r['called']):,} could erase the increase after filling gaps."
    )
    print("That tests fragility. The actual error rate is unknown. Neither")
    print("detailed view passed the sampling check consistently.")


def spacing():
    print("MEASURED    Why do two TFs look like neighbors?")
    print("Six-site reporter, background 0, 24 hours, two sites called bound.")
    print("Of the 15 possible pairs, 5 are neighbors. Nucleosome calls can")
    print("exclude some placements on each molecule.\n")
    rows = study_rows(
        "available",
        series="main",
        design="b0_6sites",
        level=1440,
        rule="flank",
        subset="two_bound",
    )
    print("  Fraction next to each other            Rep 1    Rep 2")
    for label, field in (
        ("Random among all six sites", "uniform"),
        ("Random among available sites", "available"),
        ("In the authors' TF calls", "observed"),
    ):
        values = [float(r[field]) for r in sorted(rows, key=lambda r: r["name_rep"])]
        print(f"  {label:<37} {values[0]:6.1%}   {values[1]:6.1%}")
    print("\nOne program assigned both TFs and nucleosomes. The apparent")
    print("clustering is sensitive to that assignment. Attraction is unresolved.")


def exposure():
    print("MEASURED    Which part of the molecule distinguishes the samples?")
    print("Seven-site reporter, background 0. Chance that the first sample")
    print("has more marks than the second. Ties count half.\n")
    print("  Comparison                         Downstream   Between motifs")
    for key, label in (
        ("dose", "High vs low inducing dose"),
        ("alpha6", "Control vs alpha-amanitin, 6 h"),
        ("flavo90", "Control vs flavopiridol, 90 min"),
    ):
        (r,) = study_rows(
            "decision", "exposure", contrast=key, method="gapped", mode="full"
        )
        print(
            f"  {label:<35} {float(r['down_rank']):7.1%}       {float(r['gap_rank']):7.1%}"
        )
    print("\nThe dose comparison failed our prediction. Flavopiridol put the")
    print("two regions on opposite sides of 50%. Marks alone do not identify")
    print("the protein involved.")


def reporters():
    for view in (
        timing,
        matched,
        spacing,
        exposure,
        activation,
        expression,
        dose,
        challenge,
    ):
        view()
        print()


def pairing():
    from pairing.terminal import overview

    overview()


def versions():
    from shapes.terminal import versions as show_versions

    show_versions()


if __name__ == "__main__":
    choices = {
        "versions": versions,
        "pairing": pairing,
        "reporters": reporters,
        "time": timing,
        "matched": matched,
        "spacing": spacing,
        "exposure": exposure,
        "challenge": challenge,
        "dose": dose,
        "activation": activation,
        "expression": expression,
        "summary": summary,
        "validation": validation,
        "screening": screening,
        "targets": targets,
        "sites": sites,
        "scores": performance,
        "scales": resolution,
        "coverage": coverage,
        "regions": regions,
        "detail": detail,
    }
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "view",
        nargs="?",
        choices=[
            *choices,
            "association",
            "quartets",
            "resolution",
            "order",
            "patches",
            "changes",
            "series",
            "letters",
            "triage",
            "compact",
            "recheck",
            "swaps",
            "reuse",
            "combinations",
            "triples",
            "shapes",
            "within",
            "hidden",
            "links",
            "masks",
            "region",
            "pattern",
            "edit",
            "shortlist",
            "window",
        ],
        default="summary",
    )
    ap.add_argument("--radius", type=int, choices=(64, 128, 192))
    ap.add_argument("--threshold", type=int, choices=(35, 50, 65))
    ap.add_argument("key", nargs="?", help="A region, edit or window code")
    ap.add_argument(
        "--group",
        type=str.upper,
        choices=("LL", "LH", "HL", "HH"),
        help="Default flank group for a saved edit",
    )
    ap.add_argument("--site", type=int, help="Inspect one position within --group")
    ap.add_argument(
        "--joint",
        type=int,
        help="Try another joint count with one within or triples edit",
    )
    ap.add_argument(
        "--response",
        choices=("left", "middle", "right"),
        help="Choose the response in triples",
    )
    ap.add_argument(
        "--filter",
        action="append",
        choices=("all", "fixed", "limited", "room", "weak", "repeated", "unrepeated"),
        help="List archived spaced triples. Repeat to combine filters, optionally within one window.",
    )
    ap.add_argument(
        "--limit", type=int, help="Rows to display with --filter (default 10)"
    )
    ap.add_argument(
        "--results",
        type=Path,
        help="Review an edit or window from a new scan directory",
    )
    ap.add_argument(
        "--pair",
        type=int,
        nargs=2,
        metavar=("LEFT", "RIGHT"),
        help="Inspect a retained pair for an archived edit or a shortlisted original pair",
    )
    from footprint_atlas.compact_cli import trio_options
    trio_options(ap)
    ap.add_argument(
        "--compare", action="store_true",
        help="With compact and one edit ID, compare readout lists",
    )
    ap.add_argument(
        "--max-opposing",
        type=int,
        help="With order and a full edit ID, limit the number of incomplete molecules opposing the observed pair sign",
    )
    ap.add_argument(
        "--explain",
        choices=("sites", "more", "less"),
        help="With order and an edit ID, show coverage at every site or all selected definitions",
    )
    ap.add_argument("--family",choices=("site","pair","triangle","short","long"),
                    help="Readout family for the combination report")
    args = ap.parse_args()
    if (args.compare or args.sides or args.trio) and (
        args.view != "compact" or "-" not in (args.key or "") or args.pair
    ):
        ap.error("Use --compare, --sides or --trio with compact and one edit ID")
    if args.family and args.view!="combinations":
        ap.error("Use --family with combinations")
    if args.explain and (
        args.view != "order"
        or args.pair
        or args.max_opposing is not None
        or not args.key
    ):
        ap.error("Use --explain with order and an edit ID by itself")
    if args.max_opposing is not None and args.view != "order":
        ap.error("--max-opposing applies to order")
    if args.joint is not None and (
        args.view not in ("within", "triples") or not args.key
    ):
        ap.error("Use --joint with within or triples and one edit")
    if args.response and args.view != "triples":
        ap.error("--response applies only to triples")
    if args.limit is not None and not args.filter:
        ap.error("--limit requires --filter")
    if args.filter and (
        args.view != "triples" or args.response or args.joint is not None
    ):
        ap.error("Use --filter with triples, without --response or --joint")
    if args.site is not None and not args.group:
        ap.error("Use --site with --group")
    if args.group and (args.view != "edit" or not args.key or args.results):
        ap.error("Use --group with an archived edit")
    if args.pair and (
        args.view not in {"hidden", "association", "links", "order", "letters", "compact"} or not args.key
    ):
        ap.error(
            "Use --pair with letters and a base, compact, association, order or hidden and an edit ID, or links and a window"
        )
    if args.results and args.view not in {"edit", "window"}:
        ap.error("Use --results with the edit or window view")
    if args.view != "pattern" and (args.threshold or args.radius):
        ap.error("Use threshold and radius with the pattern view")
    if args.view == "compact":
        from compact.terminal import show

        try:
            show(args.key, args.pair, args.compare, args.sides, args.trio)
        except (ValueError, OSError) as e:
            ap.error(str(e))
    elif args.view == "triage":
        from triage.terminal import show

        try:
            show(args.key)
        except (ValueError, OSError) as e:
            ap.error(str(e))
    elif args.view == "letters":
        from letters.terminal import show

        try:
            show(args.key, args.pair)
        except (ValueError, OSError) as e:
            ap.error(str(e))
    elif args.view == "series":
        from series.terminal import show

        try:
            show(args.key)
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "changes":
        from footprint_atlas.changes import show
        from movement.mouse import read
        from movement.reporters import summary

        try:
            if args.key == "reporters":
                summary()
            elif args.key and "-" not in args.key:
                show(read(),window=args.key)
            else:
                show(read(),edit=args.key)
        except ValueError as e:
            ap.error(str(e))
    elif args.view in ("recheck", "swaps", "reuse"):
        from recheck.terminal import show as show_mouse
        from swaps.terminal import reuse, show as show_reporters

        try:
            if args.view == "reuse":
                if args.key:
                    ap.error("Use reuse without a key")
                reuse()
            elif args.view == "recheck":
                show_mouse(args.key)
            else:
                show_reporters(args.key)
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "combinations":
        from combinations.tables import read as combined
        from footprint_atlas.combination_view import display
        try:
            region=args.key.split("-",1)[0] if args.key else None
            display(combined(region),args.key if region!=args.key else None,
                    region if region==args.key else None,args.family or "pair")
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "patches":
        from patches.terminal import show

        try:
            show(args.key)
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "order":
        from ordering.terminal import show

        try:
            show(args.key, args.pair, args.max_opposing, args.explain)
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "resolution":
        from resolution.terminal import show

        try:
            show(args.key)
        except ValueError as e:
            ap.error(str(e))
    elif args.view == "triples":
        from triples.terminal import listing, show

        try:
            if args.filter:
                listing(args.filter, args.key, 10 if args.limit is None else args.limit)
            else:
                show(args.key, args.joint, args.response)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view == "quartets":
        from quartets.terminal import show

        try:
            show(args.key)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view in {"shapes", "within"}:
        from shapes import terminal

        try:
            if args.view == "shapes":
                terminal.overview(args.key)
            else:
                terminal.show(args.key, args.joint)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view == "association":
        from association.terminal import show

        try:
            show(args.key, args.pair)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view == "links":
        from pairing.terminal import region as show_links

        try:
            show_links((args.key or "W00").upper(), args.pair)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view == "masks":
        from reference.terminal import display

        try:
            display(args.key)
        except (ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.view == "hidden":
        from hidden import terminal

        try:
            if args.key:
                terminal.detail(args.key, args.pair)
            else:
                terminal.summary()
        except (OSError, ValueError) as exc:
            ap.error(str(exc))
    elif args.view == "pattern":
        from fiber.networks import data, table

        try:
            table(data(), args.key, args.radius or 128, args.threshold or 50)
        except ValueError as exc:
            ap.error(str(exc))
    elif args.view == "region":
        region(args.key, ap)
    elif args.view == "edit":
        if args.group:
            from scripts.profile_counts import one, unpack
            from footprint_atlas.review import group_profile

            try:
                record = one(unpack(), args.key)
                print(f"SMFNET PREDICTION    {args.key}    Default map, later draws")
                group_profile(record, args.group, args.site)
            except (ValueError, OSError) as exc:
                ap.error(str(exc))
        elif args.results:
            own_edit(args.key, args.results, ap)
        else:
            edit(args.key, ap)
    elif args.view == "shortlist":
        shortlist(args.key, ap)
    elif args.view == "window":
        from variants import overview

        try:
            panels = overview.load(
                args.results or BASE / "variants" / "results" / "default"
            )
            if args.key not in panels:
                ap.error("Select a window in edits.csv")
            overview.text(panels[args.key])
        except (KeyError, ValueError, OSError) as exc:
            ap.error(str(exc))
    elif args.key:
        ap.error("This view does not take a code")
    else:
        choices[args.view]()
