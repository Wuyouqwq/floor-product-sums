import unittest
from decimal import Decimal, localcontext
from fractions import Fraction

from math_ai.core.surd_cost import SurdCost, floor_grid_product, squarefree_decomposition


class SurdCostTests(unittest.TestCase):
    def test_squarefree_decomposition(self):
        self.assertEqual(squarefree_decomposition(180), (5, 6))
        self.assertEqual(squarefree_decomposition(36), (1, 6))

    def test_grid_normalization(self):
        self.assertEqual(SurdCost.from_grid(387, 180).terms, ((5, Fraction(129, 10)),))
        self.assertEqual(SurdCost.from_grid(131, 36).terms, ((1, Fraction(131, 6)),))

    def test_sqrt_fraction(self):
        self.assertEqual(SurdCost.from_sqrt_fraction(Fraction(8, 9)).terms, ((2, Fraction(2, 3)),))

    def test_mixed_addition(self):
        cost = SurdCost.make({5: Fraction(17, 5)}) + SurdCost.make({2: Fraction(15)})
        with localcontext() as ctx:
            ctx.prec = 80
            expected = (
                Decimal(15) * Decimal(2).sqrt() + Decimal(17) / Decimal(5) * Decimal(5).sqrt()
            )
        self.assertEqual(cost.terms, ((2, Fraction(15)), (5, Fraction(17, 5))))
        self.assertLess(abs(cost.decimal() - expected), Decimal("1e-70"))

    def test_floor_grid_product(self):
        self.assertEqual(floor_grid_product(5, 5, 2, 2), 3)
        self.assertEqual(floor_grid_product(2, 5, 2, 5), 0)


if __name__ == "__main__":
    unittest.main()
