"""Widen the excluded neighborhood. Keep survival of a link separate from reselection."""

import numpy as np

from association import TESTS
from gates import choice, repeat
from limits import signed_lower
from pairs import agreement_delta, retained, splits, support

GUARDS = (5, 10, 15, 25, 50)


def comparisons(windows, observed, extra):
    for w, (sites, z) in sorted(windows.items()):
        for t, alt in sorted(z.items()):
            if t == "WT":
                continue
            original = None
            for guard in GUARDS:
                keep = retained(sites, t, guard)
                p = sites[keep]
                key = w + "-" + t
                row = dict(
                    edit=key, guard=guard, retained=len(p), extra=int((w, t) in extra)
                )
                if len(p) < 2:
                    yield dict(**row, status="few_sites")
                    continue
                f, a, b, c, pooled = splits(z["WT"][:, keep], alt[:, keep])
                idx = choice(a, b, c)
                good = repeat(a, b, 10)
                left, right = c.ij[0][idx], c.ij[1][idx]
                ref = (int(p[left]), int(p[right]))
                if guard == 5 and good[idx]:
                    original = ref
                was = original is not None
                same = was and original == ref
                if was and np.isin(original, p).all() and not same:
                    raise ValueError("An available maximizer must remain selected")
                early, later = f.hits(False), c.hits(False)
                matches = int(((early != 0) & (early == later)).sum())
                row.update(
                    status="ok",
                    pairs=len(good),
                    left=ref[0],
                    right=ref[1],
                    flagged=int(good[idx]),
                    original=int(was),
                    same_pair=int(same),
                    replacement=int(was and not same and good[idx]),
                    first=a.same[idx] / a.n,
                    second=b.same[idx] / b.n,
                    pilot_max=max(abs(f.profile)) / 64,
                    check_max=max(abs(c.profile)) / 128,
                    two=matches,
                    whole=matches if f.quiet and c.quiet else 0,
                    **support(observed[w][0][:, keep], left, right),
                )
                if (w, t) in extra:
                    u, v = extra[w, t]
                    i, j = np.searchsorted(sites, ref)
                    sign = 1 if c.same[idx] >= 0 else -1
                    shift = agreement_delta(u, v, i, j)
                    lo = signed_lower(sign * shift, 0.05 / (TESTS * len(GUARDS)))
                    row.update(
                        extra_n=len(u),
                        extra_agree=shift.mean(),
                        extra_left=(v[:, i].astype(int) - u[:, i]).mean(),
                        extra_right=(v[:, j].astype(int) - u[:, j]).mean(),
                        shift_lower=lo,
                        extra_repeat=int(
                            good[idx] and sign * shift.sum() * 10 >= len(shift)
                        ),
                        supported=int(good[idx] and lo > 0.1),
                    )
                yield row


def summarize(rows, diagnosis):
    deep = {r["edit"]: r for r in diagnosis if r["part"] == "extra"}
    ten = {k for k, r in deep.items() if r["selected"] and r["shift_lower"] > 0.1}
    for guard in GUARDS:
        current = [r for r in rows if r["guard"] == guard and r["status"] == "ok"]
        if guard == 5:
            for r in current:
                if r["extra"]:
                    q = deep[r["edit"]]
                    if (
                        r["left"],
                        r["right"],
                        r["flagged"],
                        r["extra_repeat"],
                        r["extra_agree"],
                    ) != (
                        q["left"],
                        q["right"],
                        q["selected"],
                        q["reproduced"],
                        q["raw"],
                    ):
                        raise ValueError("Different original winner")

        def n(col, data=current):
            return sum(bool(r.get(col)) for r in data)

        subset = [r for r in current if r["edit"] in ten]
        supported = [r for r in current if r.get("supported")]
        yield dict(
            guard=guard,
            available=len(current),
            pairs=sum(r["pairs"] for r in current),
            two=n("two"),
            whole=n("whole"),
            flagged=n("flagged"),
            same_pair=n("same_pair"),
            replacement=n("replacement"),
            extra=n("extra"),
            extra_flagged=n("flagged", [r for r in current if r["extra"]]),
            extra_repeat=n("extra_repeat"),
            supported=len(supported),
            supported_regions=len({r["edit"][:3] for r in supported}),
            original_ten_same=n("same_pair", subset),
            original_ten_flagged=n("flagged", subset),
            original_ten_repeat=n("extra_repeat", subset),
            original_ten_supported=n("supported", subset),
            other_supported=len(supported) - n("supported", subset),
        )
