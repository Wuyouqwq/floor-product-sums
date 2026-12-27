from __future__ import annotations

from fractions import Fraction
import unittest

from math_ai.theory.fixed_n4_symmetric_polish import reduced_value  # noqa: E402
from math_ai.core.polish import Edge, polish_graph  # noqa: E402


class SymmetricPolishTest(unittest.TestCase):
    def compare_with_generic(self, a: int, b: int, e: int, c: int) -> None:
        value, A, C, D = reduced_value(a, b, e, c)
        # Decimal multiplication at the process default precision can round a
        # feasible 80-digit product back below its integer boundary.  Compare
        # the returned finite decimals as exact rationals instead.
        exact_A, exact_C, exact_D = map(Fraction, (A, C, D))
        self.assertGreaterEqual(exact_A * exact_A, a)
        self.assertGreaterEqual(exact_A * exact_C, b)
        self.assertGreaterEqual(exact_A * exact_D, e)
        self.assertGreaterEqual(exact_C * exact_D, c)
        edges = (
            Edge(0, 1, a),
            Edge(0, 2, b),
            Edge(1, 2, b),
            Edge(0, 3, e),
            Edge(1, 3, e),
            Edge(2, 3, c),
        )
        generic = polish_graph(4, edges, tolerance=2e-14, max_sweeps=200_000)
        self.assertTrue(generic.converged)
        self.assertAlmostEqual(float(value), generic.feasible_cost, places=9)

    def test_m490_graph(self) -> None:
        self.compare_with_generic(91, 82, 81, 73)

    def test_small_parameter_grid(self) -> None:
        for a in (2, 5, 11):
            for b in (2, 4, 7):
                for e in (1, 2, 4):
                    for c in (1, 3, 6):
                        self.compare_with_generic(a, b, e, c)


if __name__ == "__main__":
    unittest.main()
