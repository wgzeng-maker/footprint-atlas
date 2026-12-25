"""Coverage on either side of the grouping interval, without selecting on values."""

import argparse
from statistics import median
from run import DEFAULT, FOLDER, encode
from reference.flow import unmatched
from footprint_atlas import data, reference
from footprint_atlas.core import check


def summarize(cohorts, rows):
    study = [q for q in cohorts if q["bracketed_rows"] >= 20]
    use = [r for r in rows if r["status"] == "available"]
    compare = [r for r in study if r["other_rows"] >= 20]
    stats = dict(windows=len(cohorts), eligible=len(study), edits=len(use))
    for subset in ("bracketed", "other"):
        for var in ("rows", "resolved", "complete"):
            key = subset + "_" + var
            stats[key] = sum(r[key] for r in cohorts)
    for k in ("complete", "all_low", "bracketed_low"):
        cases = [r for r in use if r[k] >= 0.1]
        stats[k + "_edits"] = len(cases)
        stats[k + "_windows"] = len({r["window"] for r in cases})
        stats[k + "_median"] = median(r[k] for r in use)
    stats.update(
        comparable=len(compare),
        low=median(r["low"] for r in compare),
        high=median(r["high"] for r in compare),
        positive=sum(r["low"] > 0 for r in compare),
    )
    rates = [r["mean_absolute"] for r in compare if r["mean_absolute"] is not None]
    stats.update(
        windows_with_sites=len(rates), median_absolute=median(rates) if rates else None
    )
    return stats


def analyze():
    windows = data.checked(data.files("archive"), "predicted")
    cohort = []
    output = []
    for w in windows:
        info = reference.labels(w, DEFAULT)
        if info["status"] != "complete":
            continue
        gate = info["selection"]
        row = dict(window=w.name)
        for name in ("bracketed", "other"):
            for k, v in gate[name].items():
                row[name + "_" + k] = (
                    "|".join(map(str, v[1:])) if k == "frequency" else v
                )
        check(
            row["bracketed_resolved"] + row["other_resolved"] == info["resolved"],
            "Label selection lost rows",
        )
        if "difference" in gate:
            verify = unmatched(
                gate["bracketed"]["frequency"], gate["other"]["frequency"]
            )
            check(
                gate["difference"]["numerator"] == verify, "Incorrect subset difference"
            )
            row.update(
                low=gate["difference"]["low"],
                high=gate["difference"]["high"],
                positions=gate["positions"],
                mean_absolute=gate["mean_absolute"],
            )
        cohort.append(row)
        for tag in sorted(w.edits):
            entry = dict(window=w.name, edit=w.key(tag), status="insufficient")
            main = reference.stress(w, tag, DEFAULT)
            entry.update(
                complete=main["complete"], all_low=main["low"], all_high=main["high"]
            )
            alt = reference.stress(w, tag, DEFAULT, spanning=True)
            if alt:
                check(
                    alt["numerator"] == unmatched(alt["alt"], alt["wt"]),
                    "Flow mismatch",
                )
                check(
                    alt["complete"] == main["complete"], "Changed complete predictions"
                )
                entry.update(
                    status="available",
                    bracketed_low=alt["low"],
                    bracketed_high=alt["high"],
                    witness=alt["witness"],
                    masks=alt["masks"],
                    wt="|".join(map(str, alt["wt"][1:])),
                    alt="|".join(map(str, alt["alt"][1:])),
                )
            output.append(entry)
    check(len(cohort) == 105 and len(output) == 719, "Window counts")
    return dict(selection=cohort, spanning=output, subset=[summarize(cohort, output)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    results = analyze()
    for name, rows in results.items():
        expected = encode(rows)
        f = FOLDER / (name + ".csv")
        if a.write:
            f.write_bytes(expected)
        check(expected == f.read_bytes(), "Different subset calculation at " + name)
    s = results["subset"][0]
    print(
        "At least 10 points after masking",
        s["all_low_edits"],
        "on all original masks and",
        s["bracketed_low_edits"],
        "on the subset, out of",
        s["edits"],
        "comparable edits.",
    )
    print(
        "The subset conditions on where readings exist. Selection can change the population."
    )


if __name__ == "__main__":
    main()
