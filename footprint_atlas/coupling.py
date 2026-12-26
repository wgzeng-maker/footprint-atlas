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
    return Panel(names, dict(groups), tuple(omitted))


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


def calculate(group, samples, rate, family):
    from . import odds_change as exact

    base = []
    adjusted = []
    details = []
    blank = False
    for sample in samples:
        if sample not in group:
            blank = True
            details.append(dict(sample=sample, status="absent"))
            continue
        x, y = group[sample]
        budgets = tuple(int(sum(h) * rate) for h in (x, y))
        calls = tuple(sum(h[:4]) for h in (x, y))
        unknown = not min(calls)
        blank |= unknown
        point = exact.observed(x, y)
        worst = exact.worst(x, y, budgets)
        base.append(point)
        adjusted.append(worst)
        details.append(
            dict(
                sample=sample,
                status="unreadable" if unknown else "recorded",
                wt=x,
                alt=y,
                wt_n=calls[0],
                alt_n=calls[1],
                wt_budget=budgets[0],
                alt_budget=budgets[1],
                lower_p=decimal(worst.decrease),
                upper_p=decimal(worst.increase),
                **summarize(x, y),
            )
        )
    if blank:
        return dict(
            status="unresolved",
            called=None,
            sign=None,
            decrease=None,
            increase=None,
            p_adjusted=None,
            break_rate=None,
            weakest=None,
            samples=details,
        )
    known = exact.conjunction(base)
    bound = exact.conjunction(adjusted)
    selected = bound.passes(family)
    start = weakest = None
    if selected:
        evidence = []
        for row in details:
            t = exact.tipping(row["wt"], row["alt"], bound.sign, family)
            row["break_rate"] = str(t.rate)
            row["wt_errors"], row["alt_errors"] = t.budgets
            row["wt_witness"], row["alt_witness"] = t.before, t.after
            row["failure_p"] = decimal(t.p)
            evidence.append((t.rate, row["sample"]))
        cut, weakest = min(evidence)
        start = str(cut)
    return dict(
        status="passed" if selected else "inconclusive",
        called=known.sign if known.passes(family) else 0,
        sign=bound.sign if selected else 0,
        decrease=decimal(bound.decrease),
        increase=decimal(bound.increase),
        p_adjusted=decimal(bound.adjusted(family)),
        break_rate=start,
        weakest=weakest,
        samples=details,
    )


def run(panel, rate, family=None):
    from fractions import Fraction
    from . import __version__

    if not isinstance(rate, Fraction) or not 0 <= rate <= 1:
        raise ValueError("Use an error fraction between zero and one")
    if family is None:
        family = max(len(panel.rows), 1)
    if type(family) is not int or not max(len(panel.rows), 1) <= family <= SAFE_INT:
        raise ValueError("Family must include all supplied pairs across edits")
    results = []
    for (e, i, j), group in sorted(panel.rows.items()):
        z = calculate(group, panel.samples, rate, family)
        results.append(dict(edit=e, left=i, right=j, **z))
    return dict(
        format=store.FORMAT,
        version=__version__,
        kind="coupling",
        rate=str(rate),
        family=family,
        labels=panel.samples,
        omitted=panel.omitted,
        rows=results,
        assumption="Independent categorical reads per version with fixed sample membership. Two directions, all samples in the same direction, family error target 5%.",
    )
