"""Mathematical and design checks independent of the published scores."""

from dataclasses import replace
from itertools import combinations
from unittest import TestCase
import numpy as np
from scipy.integrate import solve_ivp

from .extract import reduce_calls, reconcile, SCHEDULE
from .forecast import BASE, blind_control, fold, inputs, predict, split
from .kinetics import active, binding, replay
from .measures import vector, load, SITES
from .score import scoring, strata, evaluate


class Molecules(TestCase):
    def test_order_and_missing(self):
        import io

        header = (
            b"\t".join(
                [b"id"] + [b"_"] * 18 + [f"tfbs_{i}".encode() for i in range(1, 10)]
            )
            + b"\n"
        )
        row = b"group-1" + b"\t" * 19 + b"True\tFalse\tTrue" + b"\t" * 7 + b"\n"
        groups = {b"group": (("main", 0, 3, 1, 120), {})}
        actual = reduce_calls(io.BytesIO(header + row), groups)
        self.assertEqual(actual[b"group"], [0, 0, 0, 0, 0, 1, 0, 0])
        extra = row.replace(b"group-1", b"group-read-part-1")
        other = row.replace(b"group-1", b"group2-1")
        self.assertEqual(
            reduce_calls(io.BytesIO(header + extra + other), groups), actual
        )
        with self.assertRaises(ValueError):
            reduce_calls(
                io.BytesIO(header + row), {**groups, b"group-extra": groups[b"group"]}
            )
        with self.assertRaises(ValueError):
            reduce_calls(io.BytesIO(header + row.replace(b"False", b"")), groups)

    def test_reconciliation(self):
        summary = dict(
            molecules=3,
            fraction_promoters_active=1 / 3,
            avg_tf_bound=1,
            fraction_enhancers_tf_bound=2 / 3,
            binding_histogram="0:0.3333,1:0.3333,2:0.3333",
        )
        self.assertEqual(reconcile([1, 1, 0, 1], 2, summary), (3, 1))
        for k in (
            "avg_tf_bound",
            "fraction_enhancers_tf_bound",
            "fraction_promoters_active",
        ):
            with self.assertRaises(ValueError):
                reconcile([1, 1, 0, 1], 2, summary | {k: 0.9})

    def test_identical_site_frequencies(self):
        together = vector([30, 0, 0, 30], 2)
        separate = vector([0, 30, 30, 0], 2)
        independent = vector([15, 15, 15, 15], 2)
        for k in (*BASE[2:], "site1", "site2"):
            self.assertEqual(together[k], separate[k])
        self.assertAlmostEqual(together["excess"], 15 / 59)
        self.assertAlmostEqual(separate["excess"], -15 / 59)
        self.assertEqual(independent["excess"], 0)
        self.assertAlmostEqual(independent["zero_extra"], 0)

    def test_pair_and_delete_one(self):
        hist = [6, 1, 4, 3, 11, 1, 3, 2]
        xx = np.repeat([[int(b) for b in f"{i:03b}"] for i in range(8)], hist, axis=0)
        x = vector(hist, 3)

        def covariance(raw):
            return np.mean(
                [
                    np.cov(raw[:, i], raw[:, j])[0, 1]
                    for i, j in combinations(range(3), 2)
                ]
            )

        self.assertAlmostEqual(x["excess"], covariance(xx))
        self.assertAlmostEqual(6 * x["diff2"], x["var"] - x["ind_var"])
        jack = [covariance(np.delete(xx, i, axis=0)) for i in range(len(xx))]
        self.assertAlmostEqual(np.std(jack) * np.sqrt(len(xx) - 1), x["pair_jack"])
        expected = np.zeros(4)
        p = xx.mean(axis=0)
        for i in range(8):
            b = np.array([int(d) for d in f"{i:03b}"])
            expected[sum(b)] += np.where(b, p, 1 - p).prod()
        np.testing.assert_allclose([x[f"expected{j}"] for j in range(4)], expected)


class Kinetics(TestCase):
    def test_calculus(self):
        for start, end, p0, m, half, amp, on, off in (
            (0, 48, 0.02, 3, 2.1, 0.52, 0.11, 0.16),
            (2, 8, 0.21, 2.3, 1.7, 0.85, 0.02, 0.03),
            (0, 6, 0.9, 0, 2, 0.45, 0.003, 0.4),
            (1, 42, 0.02, 3, 2.1, 0.1, 0.04, 0),
        ):

            def rhs(t, p):
                return on * m * (1 - amp * 2 ** (-t / half)) * (1 - p) - off * p

            oracle = solve_ivp(
                rhs, (start, end), [p0], rtol=1e-12, atol=1e-13, method="DOP853"
            )
            self.assertAlmostEqual(
                active(start, end, p0, m, half, amp, on, off),
                oracle.y[0, -1],
                places=10,
            )
        self.assertEqual(binding(2, 2, 0.6), 0.7)
        self.assertAlmostEqual(active(2, 2, 0.35, 2, 1, 0.2, 0.1, 0.03), 0.35)
        with self.assertRaises(ValueError):
            active(2, 1, 0.35, 2, 1, 0.2, 0.1, 0.03)

    def test_replay_conventions(self):
        fits, points = replay(load())
        fit = {r["fit"]: r for r in fits}
        self.assertAlmostEqual(fit["notebook"]["on"], 0.01757174, delta=0.00002)
        self.assertAlmostEqual(fit["notebook"]["off"], 0.12631662, delta=0.00002)
        self.assertAlmostEqual(fit["notebook"]["reversed_r2"], 0.90, delta=0.005)
        for method in ("caption", "caption24"):
            values = [
                r
                for r in points
                if r["fit"] == method and r["sites"] == 7 and r["minute"] == 2880
            ]
            self.assertGreater(values[0]["active_fit"], 0.66)
            self.assertAlmostEqual(
                np.mean([r["active"] for r in values]), 0.31613, places=4
            )


class Holdout(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.obs = load()

    def test_panel(self):
        self.assertEqual(len(self.obs), 522)
        self.assertEqual(sum(r.molecules for r in self.obs.values()), 2877186)
        self.assertEqual(len({(p, r, t) for p, g, n, r, t in self.obs}), 18)

    def test_access_only_eligible_inputs(self):
        for panel in ("main", "control"):
            bg, rep = 1, 2
            groups, reps = split(panel, bg, rep)
            self.assertEqual(groups, (0, 2))
            self.assertEqual(reps, (1,) if panel == "main" else (1, 2))
            limited = {}
            for k, row in self.obs.items():
                p, g, n, r, t = k
                if (
                    p == "main"
                    and g != bg
                    and r in reps
                    and n in SITES
                    and t in SCHEDULE
                ):
                    limited[k] = row if t in (120, 480) else replace(row, active=None)
                if p == panel and g == bg and r == rep and t == 120:
                    limited[k] = row
            wanted = fold(self.obs, panel, bg, rep)
            self.assertEqual(fold(limited, panel, bg, rep), wanted)
            missing = limited.copy()
            missing.pop((panel, bg, 3, rep, 120))
            with self.assertRaises(KeyError):
                fold(missing, panel, bg, rep)

    def test_independent_ridge_reference(self):
        obs = self.obs
        train = [obs["main", g, n, 1, 120] for g in (0, 2) for n in SITES]
        test = [obs["main", 1, n, 2, 120] for n in SITES]
        y = np.array([obs["main", o.bg, o.n, 1, 480].p - o.p for o in train])
        rows, _ = fold(obs, "main", 1, 2, full=False)
        for label, names in (("baseline", BASE), ("cluster", BASE + ("excess",))):
            x = inputs(train, names)
            z = (inputs(train + test, names) - x.mean(0)) / x.std(0)
            a = np.column_stack([np.ones(len(z)), z])
            penalty = np.eye(a.shape[1])
            penalty[0, 0] = 0
            matrix = np.vstack([a[:14], penalty])
            oracle = np.linalg.lstsq(
                matrix, np.r_[y, np.zeros(len(penalty))], rcond=None
            )[0]
            expected = np.clip(a[14:] @ oracle + [r.p for r in test], 0, 1)
            np.testing.assert_allclose(
                [r[label] for r in rows], expected, atol=1e-12, rtol=0
            )

    def test_scoring(self):
        for name in ("main", "control"):
            rows, _ = predict(blind_control(self.obs), name, full=False)
            out = scoring(self.obs, rows)
            summary = strata(out)
            self.assertFalse(evaluate(summary)["passes"])
            for r in summary:
                if r["group"] in ("all", "rep", "omit"):
                    self.assertLess(r["gain_pp"], 0)
            perfect = [r | dict(cluster=r["target"]) for r in out]
            self.assertTrue(evaluate(strata(scoring(self.obs, perfect)))["passes"])
