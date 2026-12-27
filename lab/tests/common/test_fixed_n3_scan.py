import unittest
from fractions import Fraction

from math_ai.core.fixed_n3_scan import balanced_triple, tau_squared


class FixedN3Tests(unittest.TestCase):
    def test_balanced_triples(self):
        self.assertEqual(balanced_triple(5), (2, 2, 1))
        self.assertEqual(balanced_triple(7), (3, 2, 2))

    def test_known_costs(self):
        self.assertEqual(tau_squared(2, 1, 1), Fraction(25, 2))
        self.assertEqual(tau_squared(2, 2, 1), Fraction(16))
        self.assertEqual(tau_squared(1, 1, 0), Fraction(8))

    def test_star_regime(self):
        self.assertEqual(tau_squared(10, 2, 1), Fraction(48))


if __name__ == "__main__":
    unittest.main()
