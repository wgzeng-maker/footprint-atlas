"""Read measured pair tables and test changes in association across samples.

One row is an ordered pair of measurements within a DNA comparison and
sample. Keep each replicate separate. No result can rescue an absent probe.
"""

from collections import defaultdict
from dataclasses import dataclass
import csv
import gzip
import re
from pathlib import Path

from . import cooccurrence, store

LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.+-]*")
SAFE_INT = 2**53 - 1
CODES = (*cooccurrence.COMPLETE, *cooccurrence.PARTIAL)
META = ("edit", "sample", "left", "right")
FIELDS = META + tuple(prefix + name for prefix in ("wt", "alt") for name in CODES)


def label(value):
    if not isinstance(value, str) or not LABEL.fullmatch(value):
        raise ValueError(
            "Use an alphanumeric label, optionally including . _ + or - after the first character"
        )
    return value


def integer(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9]+", value):
        raise ValueError(
            "Pair positions and counts must be nonnegative decimal integers"
        )
    result = int(value)
    if result > SAFE_INT:
        raise ValueError("Input is too large to display as an exact integer")
    return result


@dataclass(frozen=True)
class Panel:
    samples: tuple
    rows: dict
    omitted: tuple
    identities: dict | None = None


def parse(row):
    if row.get("source", "measured") != "measured":
        raise ValueError("Use measured counts. Check predictions with run instead.")
    i, j = integer(row["left"]), integer(row["right"])
    if i >= j:
        raise ValueError("Use two distinct positions in increasing order")
    x, y = (tuple(integer(row[prefix + k]) for k in CODES) for prefix in ("wt", "alt"))
    if max(sum(x), sum(y)) > SAFE_INT:
        raise ValueError("Table depth exceeds the viewer's exact integer range")
    return i, j, (x, y)


def table(path):
    rows = defaultdict(dict)
    samples = set()
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as stream:
        entries = csv.DictReader(stream, strict=True)
        columns = entries.fieldnames or []
        if len(set(columns)) != len(columns) or set(columns) - {"source"} != set(
            FIELDS
        ):
            raise ValueError(
                "Expected edit, sample, left, right and nine counts each for wt and alt"
            )
        for r in entries:
            if None in r:
                raise ValueError("Extra CSV values")
            edit, sample = label(r["edit"]), label(r["sample"])
            i, j, cells = parse(r)
            part = rows[edit, i, j]
            if sample in part:
                raise ValueError("Repeated comparison and sample")
            samples.add(sample)
            part[sample] = cells
    if not samples:
        raise ValueError("Empty input panel")
    return Panel(tuple(sorted(samples)), dict(rows), ())


def reports(roots):
    if not roots or len({r.resolve() for r in roots}) != len(roots):
        raise ValueError("Use distinct measured report directories")
    shapes = {}
    groups = defaultdict(dict)
    omitted = []
    present = {}
    names = tuple(f"sample{j + 1}" for j in range(len(roots)))
    for root, name in zip(roots, names, strict=True):
        manifest = store.verify(root)
        if "report.json.gz" not in manifest["files"]:
            raise ValueError("Supply measured run reports with pair tables")
        report = store.read_report(root)
        measured = [r for r in report.get("records", []) if r["source"] == "measured"]
        if not measured:
            raise ValueError(
                "No measured comparisons. Predictions are ineligible for this test."
            )
        seen = present[name] = set()
        for r in measured:
            e = label(r["edit"])
            fingerprint = r.get("comparison_hash")
            if not isinstance(fingerprint, str) or not re.fullmatch(
                "[0-9a-f]{64}", fingerprint
            ):
                raise ValueError("Rebuild the measured report to verify DNA identity")
            version = (
                fingerprint,
                r["window"],
                r["version"],
                r["start"],
                r["stop"],
                tuple(r["changes"]),
            )
            if e in seen or shapes.setdefault(e, version) != version:
                raise ValueError("Duplicate or mismatched edit identities")
            seen.add(e)
            meta = r["pairs"]
            if not meta["pairs"]:
                omitted.append(dict(edit=e, sample=name, reason=meta["status"]))
                continue
            rel = Path(r["counts"])
            if rel.parts != ("pairs", rel.name) or not rel.name.endswith(".csv.gz"):
                raise ValueError("Invalid measured pair ledger")
            n = 0
            with gzip.open(root / rel, "rt", encoding="utf-8", newline="") as stream:
                entries = csv.DictReader(stream, strict=True)
                columns = entries.fieldnames or []
                if len(columns) != len(set(columns)) or not set(FIELDS[2:]) <= set(
                    columns
                ):
                    raise ValueError(
                        "Rebuild this measured report to retain all unknown calls"
                    )
                for row in entries:
                    if None in row:
                        raise ValueError("Extra pair ledger values")
                    i, j, counts = parse(row)
                    if tuple(map(sum, counts)) != (meta["n_ref"], meta["n_alt"]):
                        raise ValueError("Pair depth mismatch")
                    part = groups[e, i, j]
                    if name in part:
                        raise ValueError("Duplicate measured pair")
                    part[name] = counts
                    n += 1
            if n != meta["pairs"]:
                raise ValueError("Missing measured pairs")
    for name in names:
        for e in sorted(shapes.keys() - present[name]):
            omitted.append(dict(edit=e, sample=name, reason="absent_edit"))
    return Panel(names, dict(groups), tuple(omitted), shapes)


def decimal(q):
    from decimal import Decimal, localcontext

    with localcontext() as ctx:
        ctx.prec = 14
        return f"{Decimal(q.numerator) / Decimal(q.denominator):.10e}"


def summarize(x, y):
    """Changes on jointly readable records, with separate denominators by version."""
    from math import log

    def values(h):
        a, b, c, d = h[:4]
        n = a + b + c + d
        strength = log((2 * a + 1) * (2 * d + 1) / ((2 * c + 1) * (2 * b + 1)))
        return (
            (c + d) / n if n else None,
            (b + d) / n if n else None,
            d / n if n else None,
            d / (c + d) if c + d else None,
            d / (b + d) if b + d else None,
            strength if n else None,
        )

    return dict(
        zip(
            ("left_shift", "right_shift", "joint", "within", "reverse", "log_odds"),
            (
                b - a if a is not None and b is not None else None
                for a, b in zip(values(x), values(y), strict=True)
            ),
            strict=True,
        )
    )


FACTORS = (2, 4, 8)
STANDARD = ("wt", "alt")
WITH_BASE = ("base_wt", "base_alt", *STANDARD)


def record(sample, after, before, rate, controlled):
    """Keep partial data visible even when the other condition is absent."""
    from . import interaction, odds_change, pair_evidence

    row = dict(sample=sample)
    for pair, keys, prefix in [
        (after, STANDARD, "later_" if controlled else ""),
        (before, WITH_BASE[:2], "base_"),
    ]:
        if pair is None:
            continue
        for k, h in zip(keys, pair, strict=True):
            row[k] = h
            row[k + "_n"] = sum(h[:4])
            row[k + "_budget"] = int(sum(h) * rate)
        row.update({prefix + k: v for k, v in summarize(*pair).items()})
    if after is None or (controlled and before is None):
        row["status"] = "absent"
        row["missing_from"] = (
            "both"
            if controlled and before is None and after is None
            else ("baseline" if after is not None else "comparison")
        )
        return row, None, None
    if controlled:
        for k in (
            "left_shift",
            "right_shift",
            "joint",
            "within",
            "reverse",
            "log_odds",
        ):
            x, y = row["base_" + k], row["later_" + k]
            row[k] = y - x if x is not None and y is not None else None
    keys = WITH_BASE if controlled else STANDARD
    if not all(row[k + "_n"] for k in keys):
        row["status"] = "unreadable"
        return row, None, None
    row.update(pair_evidence.explain(after, before))
    tables = [row[k] for k in keys]
    budgets = [row[k + "_budget"] for k in keys]
    if controlled:
        point = interaction.observed(tables)
        results = dict(interaction.bounds(tables, budgets, (1, *FACTORS)))
    else:
        point = odds_change.observed(*tables)
        results = dict(interaction.single_condition(tables, budgets, (1, *FACTORS)))
    row.update(
        status="recorded",
        lower_p=decimal(results[1].decrease),
        upper_p=decimal(results[1].increase),
    )
    return row, point, results


def exclusions(tests, family):
    """Simultaneous factors across both tails, all samples and all comparisons."""
    from .odds_change import conjunction

    cutoff = 40 * family * len(tests)
    high = low = None
    for f in FACTORS:
        r = conjunction(values[f] for values in tests)
        if high is None and r.decrease * cutoff <= 1:
            high = f
        if low is None and r.increase * cutoff <= 1:
            low = f
    return high, low


def failure(rows, sign, family, controlled):
    from . import odds_change, interaction

    evidence = []
    for row in rows:
        if controlled:
            keys = WITH_BASE
            t = interaction.tipping(tuple(row[k] for k in keys), sign, family)
            witness = t.tables
        else:
            keys = STANDARD
            t = odds_change.tipping(row["wt"], row["alt"], sign, family)
            witness = (t.before, t.after)
        row["break_rate"] = str(t.rate)
        for k, n, h in zip(keys, t.budgets, witness, strict=True):
            row[k + "_errors"] = n
            row[k + "_witness"] = h
        row["failure_p"] = decimal(t.p)
        evidence.append((t.rate, row["sample"]))
    cut, weakest = min(evidence)
    return str(cut), weakest


def calculate(group, samples, rate, family, baseline=None):
    from .odds_change import conjunction

    controlled = baseline is not None
    records = [
        record(
            s, group.get(s), baseline.get(s) if controlled else None, rate, controlled
        )
        for s in samples
    ]
    details, base, tests = zip(*records, strict=True)
    if any(t is None for t in tests):
        return dict(
            status="unresolved",
            called=None,
            sign=None,
            decrease=None,
            increase=None,
            p_adjusted=None,
            break_rate=None,
            weakest=None,
            exclude_high=None,
            exclude_low=None,
            samples=details,
        )
    known = conjunction(base)
    bound = conjunction(v[1] for v in tests)
    selected = bound.passes(family)
    start, weakest = (
        failure(details, bound.sign, family, controlled) if selected else (None, None)
    )
    high, low = exclusions(tests, family)
    return dict(
        status="passed" if selected else "inconclusive",
        called=known.sign if known.passes(family) else 0,
        sign=bound.sign if selected else 0,
        decrease=decimal(bound.decrease),
        increase=decimal(bound.increase),
        p_adjusted=decimal(bound.adjusted(family)),
        break_rate=start,
        weakest=weakest,
        exclude_high=high,
        exclude_low=low,
        samples=details,
    )


def run(panel, rate, family=None, *, baseline=None):
    from fractions import Fraction
    from . import __version__

    if not isinstance(rate, Fraction) or not 0 <= rate <= 1:
        raise ValueError("Use an error fraction between zero and one")
    keys = set(panel.rows)
    omitted = panel.omitted
    if baseline is not None:
        if set(panel.samples) != set(baseline.samples):
            raise ValueError(
                "Supply the same sample labels or replicate order at baseline"
            )
        if (panel.identities is None) != (baseline.identities is None):
            raise ValueError("Use the same type of input for both conditions")
        if panel.identities is not None:
            for e in panel.identities.keys() & baseline.identities.keys():
                if panel.identities[e] != baseline.identities[e]:
                    raise ValueError(
                        "DNA differs between baseline and comparison for " + e
                    )
        keys.update(baseline.rows)
        omitted = tuple(
            dict(z, condition=k)
            for k, records in (
                ("comparison", panel.omitted),
                ("baseline", baseline.omitted),
            )
            for z in records
        )
        if panel.identities is not None:
            omitted += tuple(
                dict(edit=e, sample=sample, reason="absent_edit", condition=name)
                for name, p, q in (
                    ("comparison", panel, baseline),
                    ("baseline", baseline, panel),
                )
                for e in sorted(q.identities.keys() - p.identities.keys())
                for sample in p.samples
            )
    if family is None:
        family = max(len(keys), 1)
    if type(family) is not int or not max(len(keys), 1) <= family <= SAFE_INT:
        raise ValueError("Family must include all supplied pairs across edits")
    results = []
    for key in sorted(keys):
        e, i, j = key
        ref = baseline.rows.get(key, {}) if baseline is not None else None
        z = calculate(panel.rows.get(key, {}), panel.samples, rate, family, ref)
        position = {}
        identity = (panel.identities or {}).get(e)
        if identity is None and baseline is not None:
            identity = (baseline.identities or {}).get(e)
        if identity and identity[-1]:
            position = dict(
                changed_first=min(identity[-1]),
                changed_last=max(identity[-1]),
                changed_bases=len(identity[-1]),
            )
        results.append(dict(edit=e, left=i, right=j, **position, **z))
    return dict(
        format=store.FORMAT,
        version=__version__,
        kind="coupling",
        baseline=baseline is not None,
        rate=str(rate),
        family=family,
        labels=panel.samples,
        omitted=omitted,
        rows=results,
        assumption="Independent categorical reads within and across the compared groups, fixed sample membership. Two directions, all samples in the same direction, family error target 5%.",
    )
