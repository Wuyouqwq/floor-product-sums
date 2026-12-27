import unittest

from math_ai.core.block_refinement import cross_score, h, internal_bonus, search
from math_ai.core.canonical_all_d import canonical_parts
from math_ai.core.polish import score_partition


class BlockRefinementTests(unittest.TestCase):
    def test_classical_formulas_are_canonical_floor_scores(self):
        for denominator in (1, 2, 3):
            for numerator in range(100):
                self.assertEqual(
                    h(denominator, numerator),
                    score_partition(canonical_parts(denominator, numerator), denominator),
                )

    def test_known_block_identities(self):
        self.assertEqual(internal_bonus((3, 2), 5), 1)
        self.assertEqual(internal_bonus((4, 2), 6), 1)
        self.assertEqual(internal_bonus((3, 3), 6), 1)
        self.assertEqual(cross_score((4, 2), (3, 3), 6), 6)

    def test_known_anomalies_are_generated(self):
        rows = search(d_max=6, t_max=10, max_parts=5, max_splits=3, top_types=50)
        keys = {(row.d, row.k, row.score) for row in rows}
        self.assertIn((5, 4, 31), keys)
        self.assertIn((6, 2, 8), keys)
        self.assertIn((6, 4, 38), keys)


if __name__ == "__main__":
    unittest.main()
