import unittest

from math_ai.core.known_frontier import KNOWN_ENDPOINTS, KNOWN_PLATEAUS, validate_known_frontier


class KnownFrontierTests(unittest.TestCase):
    def test_exact_constructions_and_monotone_costs(self):
        validate_known_frontier()

    def test_expected_boundary(self):
        self.assertEqual(KNOWN_ENDPOINTS[-1].score, 100)
        self.assertEqual(KNOWN_ENDPOINTS[-1].cost_squared.numerator, 441)
        self.assertEqual(KNOWN_ENDPOINTS[-1].cost_squared.denominator, 2)

    def test_plateaus_cover_every_score_once(self):
        covered = [m for left, right, _ in KNOWN_PLATEAUS for m in range(left, right + 1)]
        self.assertEqual(covered, list(range(101)))


if __name__ == "__main__":
    unittest.main()
