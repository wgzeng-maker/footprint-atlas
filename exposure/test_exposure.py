"""Read selection, rank identities and counterexamples for the cross-study test."""

import gzip
from importlib.util import find_spec
import io
from itertools import product
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import numpy as np

from . import controls, model, panel_reads, reads, recount, run

EDLIB = find_spec("edlib") is not None
FAST = find_spec("rapidfuzz") is not None


def fastq(data, suffix, key=b"pair"):
    return io.BytesIO(
        gzip.compress(
            b"@"
            + key
            + b"/"
            + suffix
            + b"\n"
            + data
            + b"\n+\n"
            + b"I" * len(data)
            + b"\n"
        )
    )


def frame():
    return reads.Frame(0, 630, b"T" * 235, b"T" * 374, [b"G" * 374], np.arange(10, 30))


class Mapping(unittest.TestCase):
    def test_both_mate_orders(self):
        for swap in (False, True):
            q = [fastq(b"C" * 235, b"1"), fastq(b"A" * 374, b"2")]
            lo, hi = next(reads.batches(*(q[::-1] if swap else q)))
            self.assertEqual(lo, [b"C" * 235])
            self.assertEqual(hi, [b"T" * 374])

    def test_invalid_pair(self):
        wrong = fastq(b"T" * 374, b"1", b"other")
        with self.assertRaisesRegex(ValueError, "Mate IDs"):
            list(reads.batches(wrong, fastq(b"T" * 235, b"2")))
        with self.assertRaises(ValueError):
            list(reads.batches(fastq(b"T" * 235, b"1"), fastq(b"T" * 234, b"2")))
        with self.assertRaises(ValueError):
            list(reads.batches(fastq(b"T" * 235, b"1"), io.BytesIO(gzip.compress(b""))))

    def test_projection(self):
        self.assertEqual(reads.restore(b"abcde", "2=1I1=1D1X", 5), b"abdNe")
        with self.assertRaises(ValueError):
            reads.restore(b"ab", "2=1D", 2)
        a = reads.project(frame(), [b"C" * 235], [b"T" * 374], np.array([0]))
        self.assertEqual(a.shape, (1, 630))
        self.assertTrue((a[0, 235:256] == 0).all())
        self.assertTrue((a[0, reads.PROBES] > 0).all())

    def test_mapping_ignores_marks(self):
        f = frame()
        a = [b"C" * 235, b"T" * 235]
        b = [b"T" * 374, b"C" * 374]
        idx, x, y = reads.fixed(f, a, b)
        self.assertEqual(idx.tolist(), [0, 1])
        self.assertEqual((x + y).tolist(), [0, 0])
        f.others = [b"G" * 3 + b"T" * 371]
        self.assertEqual(len(reads.fixed(f, a, b)[0]), 0)

    @unittest.skipUnless(EDLIB, "Optional full source verification")
    def test_triangle_matches_exhaustive(self):
        import edlib

        rng = np.random.default_rng(142)
        target = rng.choice([65, 71, 84], 374).astype("u1")

        def mutate(n):
            x = target.copy()
            idx = rng.choice(len(x), n, replace=False)
            x[idx] = np.where(x[idx] == 71, 84, 71)
            return x.tobytes()

        f = frame()
        f.long = target.tobytes()
        f.others = [mutate(i) for i in (5, 11, 16, 22, 38, 48)]
        hi = [mutate(j) for j in range(24)] + f.others
        idx = []
        for x in hi:
            dist = edlib.align(x, f.long)["editDistance"]
            other = min(edlib.align(x, v)["editDistance"] for v in f.others)
            if dist <= 19 and other >= dist + 4:
                idx.append(dist)
        _, d1, d2 = reads.gapped(f, reads.competitors(f), [f.short] * len(hi), hi)
        self.assertEqual(d2.tolist(), idx)
        self.assertFalse(d1.any())

    @unittest.skipUnless(EDLIB and FAST, "Optional multi-reporter source verification")
    def test_nearest_and_competitor_cutoff(self):
        from edlib import align

        templates = [b"T" * 60, b"G" * 23 + b"T" * 37, b"A" * 60]
        raw = [b"G" * j + b"T" * (60 - j) for j in range(60)]
        k, d, s = panel_reads.nearest(raw, templates)
        expected = []
        for i, r in enumerate(raw):
            (cost, best), (other, _), _ = sorted(
                (align(r, t)["editDistance"], j) for j, t in enumerate(templates)
            )
            if cost <= 19 and other >= cost + 4:
                expected.append((i, best, cost))
        self.assertEqual(list(zip(k, d, s)), expected)
        self.assertEqual(len(panel_reads.nearest([b"T" * 60], [b"T" * 60] * 2)[0]), 0)
        for delta, support in [(3, 0), (4, 1)]:
            refs = [b"T" * 60, b"A" * delta + b"T" * (60 - delta)]
            self.assertEqual(
                len(
                    panel_reads.nearest(
                        [b"G" * 19 + b"T" * 41],
                        [refs[0], b"T" * (60 - delta) + b"A" * delta],
                    )[0]
                ),
                support,
            )

    def test_missingness_and_non_targets(self):
        f = frame()
        a = np.full((6, 630), reads.T, dtype=np.uint8)
        a[0, reads.PROBES[0]] = reads.C
        a[1, reads.PROBES[0]] = 0
        a[2, reads.PROBES[15]] = 0
        a[3, 10] = reads.C
        a[4, 10:12] = reads.C
        a[5, 10:13] = 0
        stat, y = reads.clean(f, a, np.zeros(6), np.zeros(6))
        self.assertEqual(stat[:3].tolist(), [6, 4, 2])
        self.assertEqual(y[:, 0].tolist(), [1, -1, 0, 0])
        self.assertEqual(y[2, 15], -1)
        bucket = (np.zeros(len(panel_reads.FIELDS), int), np.zeros(1 << 14, int))
        panel_reads.accumulate(bucket, a, reads.PROBES, f.neutral)
        self.assertEqual(bucket[0][:6].tolist(), [6, 4, 2, 3, 1, 27])
        self.assertEqual(bucket[1][1 << 13], 1)
        self.assertEqual(bucket[1][0], 2)

    def test_grid(self):
        self.assertEqual(
            [reads.GROUPS[k].sum() for k in model.GROUPS], list(model.SIZES)
        )
        self.assertFalse((reads.G & reads.E).any())
        self.assertTrue((reads.D <= reads.OUT).all())
        self.assertTrue((reads.G | reads.E | reads.OUT).all())
        self.assertEqual(len(panel_reads.SHORT_GRID), 14)
        with self.assertRaisesRegex(ValueError, "checksum"):
            reads.reference(b"", "doughty")


class Source(unittest.TestCase):
    def test_partial_server(self):
        for resume in (True, False):
            raw = b"public data"

            def chunk(b, status=200):
                s = io.BytesIO(b)
                s.status = status
                s.headers = {"Content-Range": "bytes 4-10/11"}
                return s

            responses = [chunk(raw[:4]), chunk(raw[4:], 206) if resume else chunk(raw)]
            with (
                patch("exposure.recount.urlopen", side_effect=responses) as p,
                patch("exposure.recount.sleep"),
            ):
                self.assertEqual(
                    recount.download("https://example.org/sample", len(raw)), raw
                )
                self.assertEqual(
                    p.call_args_list[1].args[0].get_header("Range"), "bytes=4-"
                )

    def test_rejected_resume_restarts_cleanly(self):
        url = "https://example.org/sample"
        partial, full = io.BytesIO(b"bad"), io.BytesIO(b"correct")
        partial.status = full.status = 200
        error = recount.HTTPError(url, 416, "Range not satisfiable", {}, None)
        with (
            patch("exposure.recount.urlopen", side_effect=[partial, error, full]) as p,
            patch("exposure.recount.sleep"),
        ):
            self.assertEqual(recount.download(url, 7), b"correct")
            self.assertEqual(
                [c.args[0].get_header("Range") for c in p.call_args_list],
                [None, "bytes=3-", None],
            )
        with (
            patch("exposure.recount.urlopen", side_effect=error),
            self.assertRaises(recount.HTTPError),
        ):
            recount.download(url, 7)

    def test_ena_prefix(self):
        url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/x/SRR0_1.fastq.gz"
        prefix, full = io.BytesIO(b"pre"), io.BytesIO(b"checked")
        prefix.status = 200
        full.status = 206
        full.headers = {"Content-Range": "bytes 0-6/7"}
        refused = recount.HTTPError(url, 416, "Range not satisfiable", {}, None)
        with (
            patch("exposure.recount.urlopen", side_effect=[prefix, refused, full]) as p,
            patch("exposure.recount.sleep"),
        ):
            self.assertEqual(recount.download(url, 7), b"checked")
            req = p.call_args_list[-1].args[0]
            self.assertEqual(req.full_url, url + "?download=1")
            self.assertEqual(req.get_header("Range"), "bytes=0-6")

    def test_range_recovery(self):
        url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/x/SRR0_1.fastq.gz"

        def part(body, span=None):
            z = io.BytesIO(body)
            z.status = 206 if span else 200
            z.headers = {"Content-Range": span}
            return z

        error = recount.HTTPError(url, 503, "Unavailable", {}, None)
        responses = [
            part(b"abc", "bytes 0-3/8"),
            error,
            part(b"ab"),
            part(b"defg", "bytes 3-6/8"),
            part(b"h", "bytes 7-7/8"),
        ]
        with (
            patch("exposure.recount.urlopen", side_effect=responses) as get,
            patch("exposure.recount.sleep"),
        ):
            self.assertEqual(
                recount.download_ranges(url, 8, bytearray(), block=4), b"abcdefgh"
            )
            self.assertEqual(
                [x.args[0].get_header("Range") for x in get.call_args_list],
                ["bytes=0-3", "bytes=3-6", "bytes=3-6", "bytes=3-6", "bytes=7-7"],
            )
        with (
            patch(
                "exposure.recount.urlopen", side_effect=[error, error, part(b"full")]
            ),
            patch("exposure.recount.sleep"),
        ):
            self.assertEqual(recount.download(url, 4, attempts=2), b"full")
        with (
            patch("exposure.recount.urlopen", side_effect=error),
            patch("exposure.recount.sleep"),
            self.assertRaisesRegex(OSError, "Interrupted ENA"),
        ):
            recount.download_ranges(url, 8, bytearray(), attempts=2)
        for response in [part(b"xyz", "bytes 2-4/8"), part(b"abcde", "bytes 0-3/8")]:
            with (
                patch("exposure.recount.urlopen", return_value=response),
                self.assertRaisesRegex(ValueError, "partial response"),
            ):
                recount.download_ranges(url, 8, bytearray(), block=4)
        with self.assertRaisesRegex(ValueError, "recovery request"):
            recount.download_ranges("https://example.org/sample", 8, bytearray())

    def test_bad_range_and_checksum(self):
        f = io.BytesIO(b"test")
        f.status = 206
        f.headers = {"Content-Range": "bytes 1-4/5"}
        with (
            patch("exposure.recount.urlopen", return_value=f),
            self.assertRaisesRegex(ValueError, "partial"),
        ):
            recount.download("https://example.org/sample", 4)
        r = dict(
            run="SRR0",
            url1="https://ftp.sra.ebi.ac.uk/vol1/fastq/x/SRR0_1.fastq.gz",
            bytes1=4,
            md5_1="wrong",
        )
        with (
            patch("exposure.recount.download", return_value=b"test"),
            self.assertRaisesRegex(ValueError, "checksum"),
        ):
            next(recount.pair(r))


def expanded(a, b):
    return float(np.mean((a[:, None] > b[None, :]) + 0.5 * (a[:, None] == b[None, :])))


def sample(y):
    q = np.zeros(len(reads.QC), int)
    q[:3] = len(y), len(y), (y >= 0).all(1).sum()
    out = recount.summarize(
        {"run": "test", "pairs": len(y)}, len(y), {k: (q, y) for k in reads.METHODS}
    )
    return out[0][0], out[1][0]


class Scores(unittest.TestCase):
    def test_ties_and_symmetry(self):
        x = np.array([0, 5, 0, 2])
        y = np.array([1, 2, 0, 0])
        self.assertEqual(model.rank(x, x), 0.5)
        self.assertAlmostEqual(model.rank(x, y) + model.rank(y, x), 1.0)
        with self.assertRaises(ValueError):
            model.rank(np.zeros_like(x), y)
        self.assertEqual(model.rank(np.array([0, 4]), np.array([5, 0])), 1.0)

    def test_region_and_score_projection(self):
        rng = np.random.default_rng(6)
        a, b = (rng.integers(2, size=(n, 53), dtype=np.int8) for n in (22, 31))
        _, x = sample(a)
        _, y = sample(b)
        f = model.features()
        # Deliberate ties across different 4D bins.
        score = f["gap"] + 2 * f["outer"]
        v = model.score(x, y, (score, score.max() + 1))
        for k, mask in reads.GROUPS.items():
            self.assertAlmostEqual(
                v[k + "_rank"], expanded(a[:, mask].sum(1), b[:, mask].sum(1))
            )
            self.assertAlmostEqual(
                v[k + "_difference"], a[:, mask].mean() - b[:, mask].mean()
            )

        def z(u):
            return u[:, reads.G].sum(1) + 2 * u[:, reads.OUT].sum(1)

        self.assertAlmostEqual(v["score_rank"], expanded(z(a), z(b)))

    def test_bounds_exhaustive(self):
        a = np.zeros((3, 53), dtype=np.int8)
        b = a.copy()
        a[0, 0] = a[0, np.flatnonzero(reads.G)[0]] = -1
        b[0, 1] = b[1, np.flatnonzero(reads.G)[1]] = -1
        a[2, 0] = 1
        z = model.bounds(sample(a)[0], sample(b)[0])

        def diff(x, y):
            def score(m):
                return expanded(x[:, m].sum(1), y[:, m].sum(1))

            return score(reads.D) - score(reads.G)

        delta = []
        for t in product((0, 1), repeat=4):
            x, y = a.copy(), b.copy()
            x[x < 0] = t[:2]
            y[y < 0] = t[2:]
            delta.append(diff(x, y))
        self.assertAlmostEqual(min(delta), z["diff_min"])
        self.assertAlmostEqual(max(delta), z["diff_max"])
        self.assertAlmostEqual(diff(a[1:], b[2:]), z["diff_joint"])

    def test_repeats_and_empty(self):
        x = np.zeros((3, 53), np.int8)
        x[1, -1] = 1
        self.assertEqual(recount.distinct(x).shape, (2, 53))
        self.assertEqual(recount.distinct(x[:0]).shape, (0, 53))

    def test_noise_keeps_pairs(self):
        a = np.diag([1, 4, 2])
        b = np.diag([4, 3, 3])
        self.assertAlmostEqual(model.noise(a, b), 0.0)
        self.assertGreater(model.noise(a[:, ::-1], b), 0.0)

    def test_direction_requires_both_replicates(self):
        table = run.analysis()
        d = [x for x in table["decision"] if x["method"] == "gapped"]
        self.assertEqual(sum(r["passes"] == 1 for r in d), 4)
        self.assertTrue(all(r["passes"] == 0 for r in d if r["contrast"] == "dose"))
        for x in table["paired"]:
            if x["contrast"] == "alpha6" and x["rep"] == 1:
                x["down_rank"] = 0.49
        results = run.decision(table["paired"], table["missing"], table["calibration"])
        self.assertTrue(
            all(r["passes"] == 0 for r in results if r["contrast"] == "alpha6")
        )


class Controls(unittest.TestCase):
    def test_conditioning(self):
        # Different frequencies of the same two patterns, identical D given context.
        code = np.array([0, (127 << 7) + 64])
        a = controls.blocks(code, np.array([10, 90]))
        b = controls.blocks(code, np.array([75, 25]))
        self.assertAlmostEqual(a[0][:7].mean(), 0.9)
        self.assertAlmostEqual(a[1], 0.5)
        for w in (3, 7):
            common, shift = controls.standardize([x[2][w] for x in (a, b, b, b)])
            self.assertAlmostEqual(common, 0.35)
            self.assertAlmostEqual(shift, 0.0)
        c = controls.blocks(np.array([0, 64]), np.array([10, 90]))
        common, shift = controls.standardize([x[2][3] for x in (a, c, c, c)])
        self.assertEqual(common, 1.0)
        self.assertAlmostEqual(shift, 0.9)

    def test_no_support_or_bad_codes(self):
        a = tuple(np.array([1.0, 0.0]) for _ in range(2))
        b = tuple(np.array([0.0, 1.0]) for _ in range(2))
        self.assertEqual(controls.standardize([a, b, a, b]), (0.0, None))
        for code in ("0|0", "8|1", "0|16384"):
            with self.assertRaises(ValueError):
                controls.decode(dict(codes=code, counts="2|1", short_complete="3"))

    def test_common_shift_and_missings(self):
        def fake(x):
            return SimpleNamespace(
                values=dict.fromkeys(controls.MEASURES, x)
                | dict(rows=200, lo=x - 0.01, hi=x + 0.01),
                match={w: (np.ones(1), np.array([x])) for w in (3, 7)},
                sites=np.full(14, x),
            )

        v, _ = controls.contrast(*map(fake, (0.6, 0.5, 0.15, 0.05)))
        self.assertAlmostEqual(v["down"], 0)
        self.assertAlmostEqual(v["upper"], 0.04)
        self.assertAlmostEqual(v["lower"], -0.04)
        self.assertEqual(v["supported"], 1)
