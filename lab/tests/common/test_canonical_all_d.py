import unittest

from math_ai.core.canonical_all_d import canonical_parts, canonical_score, visible_events
from math_ai.core.polish import score_partition


class CanonicalAllDTests(unittest.TestCase):
    def test_formula_matches_floor_sum(self):
        for d in range(1, 20):
            for q in range(d + 1, 8 * d + 1):
                self.assertEqual(canonical_score(d, q), score_partition(canonical_parts(d, q), d))

    def test_classical_skeleton_through_100(self):
        rows = visible_events(3, 15.0)
        scores = [row.score for row in rows if row.score <= 100]
        expected = [
            1,
            2,
            3,
            4,
            6,
            7,
            9,
            10,
            12,
            15,
            16,
            18,
            21,
            22,
            25,
            28,
            30,
            36,
            40,
            42,
            45,
            49,
            51,
            55,
            56,
            57,
            66,
            70,
            72,
            78,
            81,
            84,
            91,
            92,
            100,
        ]
        self.assertEqual(scores, expected)


if __name__ == "__main__":
    unittest.main()
