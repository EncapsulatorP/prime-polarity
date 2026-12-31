"""Independent finite counts for the rational-rotation limit formulas."""

from fractions import Fraction
from math import cos, fsum, gcd, tau
from unittest import TestCase

from prime_polarity.harmonics import (
    cosine_profile,
    first_nonzero_harmonic,
    first_perfect_harmonic,
    rational_polarity,
)


class TestHarmonics(TestCase):
    def test_known_polarities_and_blind_spots(self):
        expected = {
            1: (0, 1, 1),
            2: (Fraction(1, 2), -1, 1),
            3: (Fraction(1, 3), Fraction(-1, 2), Fraction(-1, 2)),
            4: (0, 0, -1),
            6: (Fraction(-1, 3), Fraction(1, 2), Fraction(-1, 2)),
            9: (Fraction(1, 27), 0, 0),
            15: (Fraction(-1, 15), Fraction(1, 8), Fraction(1, 8)),
            18: (Fraction(-1, 27), 0, 0),
        }
        for q, values in expected.items():
            with self.subTest(q=q):
                actual = rational_polarity(q), cosine_profile(q), cosine_profile(q, 2)
                self.assertEqual(actual, values)
                for value in actual:
                    self.assertIsInstance(value, Fraction)

    def test_late_detection_and_perfect_reversal(self):
        q = 1024
        self.assertEqual(rational_polarity(q), 0)
        self.assertTrue(all(cosine_profile(q, k) == 0 for k in range(1, 512)))
        self.assertEqual(first_nonzero_harmonic(q), 512)
        self.assertEqual(first_perfect_harmonic(q), 512)
        self.assertEqual(cosine_profile(q, 512), -1)
        self.assertEqual(cosine_profile(q, q), 1)

    def test_first_detection_can_be_partial(self):
        for q, first, strength, perfect in (
            (45, 3, Fraction(1, 8), 45),
            (72, 12, Fraction(1, 2), 36),
        ):
            with self.subTest(q=q):
                self.assertEqual(first_nonzero_harmonic(q), first)
                self.assertEqual(cosine_profile(q, first), strength)
                self.assertEqual(first_perfect_harmonic(q), perfect)

    def test_against_direct_counts_and_trigonometry(self):
        for q in range(1, 65):
            with self.subTest(q=q):
                units = [r for r in range(q) if gcd(r, q) == 1]
                level = [min(r, q - r) for r in range(q)]
                # Wins minus losses, with tied pairs contributing zero.
                net = sum((level[r] > t) - (level[r] < t) for r in units for t in level)
                self.assertEqual(rational_polarity(q), Fraction(net, q * len(units)))
                means = [
                    fsum(cos(tau * k * r / q) for r in units) / len(units) for k in range(1, q + 1)
                ]
                for k, value in enumerate(means, 1):
                    self.assertAlmostEqual(float(cosine_profile(q, k)), value, places=11)
                first = next(k for k, x in enumerate(means, 1) if abs(x) > 1e-10)
                perfect = next(k for k, x in enumerate(means, 1) if abs(x) > 1 - 1e-10)
                self.assertEqual(first_nonzero_harmonic(q), first)
                self.assertEqual(first_perfect_harmonic(q), perfect)
                self.assertEqual(cosine_profile(q, perfect), -1 if q % 2 == 0 else 1)

    def test_bad_arguments(self):
        checks = (
            rational_polarity,
            cosine_profile,
            first_nonzero_harmonic,
            first_perfect_harmonic,
            lambda k: cosine_profile(5, k),
        )
        for check in checks:
            for bad in (True, False, 1.0, "3", None, Fraction(3)):
                with self.assertRaises(TypeError):
                    check(bad)
            for bad in (0, -1):
                with self.assertRaises(ValueError):
                    check(bad)
