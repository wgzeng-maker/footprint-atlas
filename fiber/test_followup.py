"""Validate the additional controls, batch inputs and fixed decision."""

import struct
import unittest
from unittest.mock import patch
import zlib

import numpy as np

import holdout
import location
import ranges


class FollowupTests(unittest.TestCase):
    def test_balanced_assignment_and_ties(self):
        x = np.array([[1, 0], [1, 0], [0, 1], [0, 1]])
        v = np.array([0, 0, 1, 1])
        p = np.array([[1.0, -1.0], [-1.0, 1.0]])
        both = np.ones(2, bool)
        good = location.explicit(x, v, p, both)
        self.assertEqual(good["accuracy"], 1)
        self.assertEqual(good["constant_accuracy"], 0.5)
        self.assertEqual(location.explicit(x, v, p[::-1], both)["accuracy"], 0)
        self.assertEqual(location.explicit(x, v, p * 0, both)["accuracy"], 0.5)

    def test_projection_null_and_positive(self):
        q = np.arange(1024)
        select = np.flatnonzero(abs(q - 512) > 32)
        x = np.sign(q - 512)
        # Odd left/right shift cannot be represented by absolute distance alone.
        p = np.stack([x, -x])
        s, r, _ = location.outside_simple("A" * 2048, p, select)
        self.assertGreater(np.linalg.norm(r), 0.98 * np.linalg.norm(s))
        s, r, _ = location.outside_simple(
            "A" * 2048, np.ones_like(p) * np.array([[1], [-1]]), select
        )
        self.assertGreater(np.linalg.norm(s), 0)
        self.assertLess(np.linalg.norm(r), 1e-12)

    def test_holdout_decision(self):
        def result(x):
            data = [
                dict(
                    region=f"{[1, 3, 6][i % 3]}-{i + 17}",
                    **{k: value for k in holdout.METRICS},
                )
                for i, value in enumerate(x)
            ]
            outcomes = holdout.summarize(data)
            self.assertEqual(sum(r["decision"] != "descriptive" for r in outcomes), 1)
            return outcomes[0]["decision"]

        self.assertEqual(result([0.02] * 24), "held_up")
        self.assertEqual(result([-0.02] * 24), "worse")
        self.assertEqual(result([1] + [0] * 23), "unclear")
        self.assertEqual(result([1, -1] * 12), "unclear")
        with self.assertRaises(ValueError):
            result([0.1] * 23)

    def test_twobit_and_n_mask(self):
        # Small twoBit with three bases before the requested window.
        data = bytearray(struct.pack("<IIII", 0x1A412743, 0, 1, 0))
        data.extend(b"\x04chrX" + struct.pack("<I", 25))
        data.extend(struct.pack("<IIIIII", 2052, 1, 0, 1, 0, 0))
        data.extend(b"\x1b" * 513)

        def get(uri, start, n):
            return bytes(data[start : start + n])

        with patch.object(ranges, "part", get):
            ref = ranges.Reference()
            self.assertEqual(ref.window("chrX", 1027), "GTCA" * 512)
            with self.assertRaises(ValueError):
                ref.window("chrX", 1024)

    def test_partial_bgzf_and_skip(self):
        def block(payload):
            stream = zlib.compressobj(wbits=-15)
            body = stream.compress(payload) + stream.flush()
            return (
                b"\x1f\x8b\x08\x04"
                + bytes(6)
                + b"\x06\x00BC\x02\x00"
                + struct.pack("<H", len(body) + 25)
                + body
                + struct.pack("<II", zlib.crc32(payload), len(payload))
            )

        a = block(b"123abc")
        b = block(b"XYZ")
        part, rest, skip = ranges.inflate(a + b[:24], 3)
        self.assertEqual((bytes(part), rest, skip), (b"abc", b[:24], 0))
        full, rest, skip = ranges.inflate(rest + b[24:], skip)
        self.assertEqual((bytes(full), rest, skip), (b"XYZ", b"", 0))
        with self.assertRaises((ValueError, zlib.error)):
            ranges.inflate(b[:-8] + b"\x01" + b[-7:], 0)
