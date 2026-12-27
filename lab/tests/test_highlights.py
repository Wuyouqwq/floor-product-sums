"""Check examples offline with the standard library. The text proves lower bounds for all real vectors."""
from fractions import Fraction
from itertools import combinations
from math import isqrt
import unittest

from math_ai.theory.choices import choices
from math_ai.theory.counts import count
from math_ai.theory.exceptions import exceptions
from math_ai.theory.inverse import catalogue
from math_ai.theory.prices import compare, peak_witness, price, query, score_of, witness
from math_ai.theory.three_counts import three_count


def direct_phi(parts):
    """Expand (p, d, n) into n copies of p/√d and compute Φ(x) pairwise using integer square roots."""
    xs = [(p, d) for p, d, n in parts for _ in range(n)]
    return sum(isqrt((p * q) ** 2 // (d * e)) for (p, d), (q, e) in combinations(xs, 2))


def total(parts):
    """Combine terms by square class to represent T(x) exactly."""
    return price([((p, d), n) for p, d, n in parts])


class Highlights(unittest.TestCase):
    def check_parts(self, m, parts):
        self.assertEqual(direct_phi(parts), m)
        self.assertEqual(total(parts), query(m)[2])

    def test_equal_split_and_plateaus(self):
        # At T=4, three equal entries, (2,1,1) and four ones give three different values of Φ.
        for parts, expected in (
            ([(4, 9, 3)], 3),
            ([(2, 1, 1), (1, 1, 2)], 5),
            ([(1, 1, 4)], 6),
        ):
            with self.subTest(parts=parts):
                self.assertEqual(total(parts), ((1, 4),))
                self.assertEqual(direct_phi(parts), expected)
                self.assertEqual(score_of(parts), expected)

        self.assertEqual(query(5)[:3], (5, 6, ((1, 4),)))
        self.assertEqual(query(5)[:3], query(6)[:3])
        self.assertEqual(query(17)[:2], (17, 18))
        self.assertEqual([count(m) for m in (17, 18)], [4, 4])
        self.check_parts(187, [(1, 1, 17), (3, 1, 1)])
        self.check_parts(187, [(1, 1, 14), (2, 1, 3)])
        self.assertEqual(count(187), 2)

    def test_seven_equal_sum_extremizers(self):
        """Check seven-entry equality cases and their boundary. The text proves the lower bound and uniqueness over the reals."""
        for m in range(1, 101):
            self.assertEqual(direct_phi([(m, m, 7)]), 21 * m)
            for h in range(1, isqrt(m) + 1):
                parts = [(m, m, 5), (m - h, m, 1), (m + h, m, 1)]
                self.assertEqual(sum(p * n for p, _, n in parts), 7 * m)
                self.assertEqual(direct_phi(parts), 21 * m - 1)
            if m > 1:
                h = isqrt(m) + 1
                parts = [(m, m, 5), (m - h, m, 1), (m + h, m, 1)]
                self.assertEqual(direct_phi(parts), 21 * m - (h * h + m - 1) // m)

    def test_single_and_mixed_radicals(self):
        # Six copies each of √5 and √2 also give Φ=213, with T strictly greater than g(213).
        mixed = [(5, 5, 6), (2, 2, 6)]
        self.assertEqual(direct_phi(mixed), 213)
        self.assertLess(compare(query(213)[2], total(mixed)), 0)
        self.check_parts(213, [(15, 105, 7), (21, 105, 4), (35, 105, 1)])
        self.check_parts(381, [(2, 2, 15), (5, 5, 3), (2, 5, 1)])
        self.assertEqual(query(213)[2], ((105, Fraction(32, 15)),))
        self.assertEqual(query(381)[2], ((2, 15), (5, Fraction(17, 5))))
        self.assertEqual((query(213)[1], query(381)[1]), (213, 381))
        self.assertEqual((count(213), count(381)), (1, 1))
        self.assertEqual(next(m for m in range(1, 382) if len(query(m)[2]) > 1), 381)

    def test_no_exact_optimizer_before_plateau_end(self):
        self.assertEqual(query(58324)[:2], (58324, 58325))
        self.assertIsNone(witness(58324))
        self.assertEqual((count(58324), count(58325)), (0, 1))
        self.check_parts(58325, [(2, 2, 233), (5, 5, 6)])

    def test_inverse_multiplicities(self):
        answers = catalogue()
        self.assertEqual((answers[13].recurring, answers[13].targets), (False, (241,)))
        # Four half-integral solutions for M=241, with denominator √4 = 2.
        for parts in (
            [(5, 4, 1), (2, 1, 10), (1, 4, 1)],
            [(2, 1, 9), (3, 4, 2), (1, 1, 2)],
            [(2, 1, 10), (3, 4, 1), (1, 1, 1), (1, 4, 1)],
            [(2, 1, 10), (1, 4, 2), (1, 1, 2)],
        ):
            self.check_parts(241, parts)
        self.assertTrue(answers[12].recurring and answers[14].recurring)
        self.assertEqual(set(range(1, 56)) - answers.keys(), {54})
        self.assertEqual((answers[55].recurring, answers[55].targets), (False, (445, 966, 1199)))
        for k in (12, 13, 14, 53, 55):
            for m in answers[k].targets:
                self.assertEqual(count(m), k)

    def test_count_drop_within_plateau(self):
        self.assertEqual(query(19356)[:3], query(19355)[:3])
        self.assertEqual((count(19356), count(19355)), (97817, 96909))

    def test_peak_distinct_values_and_exceptions(self):
        # On a plateau [L,R], T=g(M) and Φ≥M allow values of Φ from M through R.
        # Minimize the largest coordinate at each exact value, then compare the squares of those minima.
        for m in range(1, 39):
            with self.subTest(m=m):
                _, end, optimum, _ = query(m)
                peaks_squared = []
                for k in range(m, end + 1):
                    parts = peak_witness(k)
                    self.assertIsNotNone(parts, k)
                    self.assertEqual(direct_phi(parts), k)
                    self.assertEqual(total(parts), optimum)
                    peaks_squared.append(max(Fraction(p * p, d) for p, d, _ in parts))
                if m in (5, 11):
                    # Only Φ=6 or 12, respectively, permits a largest coordinate strictly below 2.
                    self.assertEqual(end, m + 1)
                    self.assertGreaterEqual(peaks_squared[0], 4)
                if m < 37:
                    self.assertLess(min(peaks_squared), 4)
                else:
                    self.assertEqual(min(peaks_squared), 4 if m == 37 else 6)

        for m, expected in (
            (38, (1, 0, None, 4)), (2712, (1480, 56, 2, 2)),
            (2713, (1125, 1, 14, 3)), (2714, (1227, 68, 1, 1)),
        ):
            with self.subTest(m=m):
                _, best = choices(m)
                e3, e4 = [exceptions(row) if row else None for row in best[2:]]
                self.assertEqual((count(m), three_count(m), e3, e4), expected)
                for cap, parts in enumerate(best, 1):
                    if parts:
                        self.assertLessEqual(len(parts), cap)
                        self.check_parts(m, parts)

    def test_rare_three_size_counts(self):
        for m, k, n in ((1703087, 2, 10077097301), (3924523, 3, 4682363350856850773)):
            with self.subTest(m=m):
                self.assertEqual((three_count(m), count(m)), (k, n))


if __name__ == "__main__":
    unittest.main()
