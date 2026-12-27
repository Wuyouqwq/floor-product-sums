import math
import unittest
from decimal import Decimal, localcontext

from math_ai.core.polish import Edge, graph_from_partition, polish_graph, score_partition
from math_ai.core.polish_decimal import polish_graph_decimal


class PolishTests(unittest.TestCase):
    def assertCostAlmost(self, parts, denominator, expected, places=10):
        n, edges = graph_from_partition(parts, denominator)
        result = polish_graph(n, edges)
        self.assertTrue(result.converged)
        self.assertLess(result.max_kkt_residual, 1e-9)
        self.assertAlmostEqual(result.feasible_cost, expected, places=places)
        self.assertLess(abs(result.feasible_cost - result.dual_value), 1e-9)

    def test_m31_first_core(self):
        parts = (5, 5, 5, 3, 2)
        self.assertEqual(score_partition(parts, 5), 31)
        self.assertCostAlmost(parts, 5, 4 * math.sqrt(5))

    def test_m31_second_core(self):
        parts = (8, 8, 5, 5, 5, 5, 4)
        self.assertEqual(score_partition(parts, 20), 31)
        self.assertCostAlmost(parts, 20, 4 * math.sqrt(5))

    def test_m31_nearest_competitor(self):
        edges = [Edge(0, 1, 5)]
        for j in range(2, 6):
            edges.append(Edge(0, j, 3))
            edges.append(Edge(1, j, 2))
        for i in range(2, 6):
            for j in range(i + 1, 6):
                edges.append(Edge(i, j, 1))
        result = polish_graph(6, edges)
        self.assertAlmostEqual(result.feasible_cost, 49 / math.sqrt(30), places=10)

    def test_decimal_resolves_nearest_gap(self):
        edges = [Edge(0, 1, 5)]
        for j in range(2, 6):
            edges.append(Edge(0, j, 3))
            edges.append(Edge(1, j, 2))
        for i in range(2, 6):
            for j in range(i + 1, 6):
                edges.append(Edge(i, j, 1))
        result = polish_graph_decimal(6, edges, precision=70)
        self.assertTrue(result.converged)
        with localcontext() as ctx:
            ctx.prec = 70
            expected = Decimal(49) / Decimal(30).sqrt()
            target = Decimal(4) * Decimal(5).sqrt()
            self.assertLess(abs(result.feasible_cost - expected), Decimal("1e-50"))
            self.assertGreater(result.feasible_cost - target, Decimal("0.0018"))
            self.assertLess(result.feasible_cost - result.dual_value, Decimal("1e-50"))


if __name__ == "__main__":
    unittest.main()
