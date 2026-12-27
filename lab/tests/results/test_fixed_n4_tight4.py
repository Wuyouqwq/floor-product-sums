from __future__ import annotations

from decimal import Decimal
import itertools
import unittest

from math_ai.theory.fixed_n4_tight4 import coordinates, maximum_deficit

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PAIR_INDEX = {frozenset(pair): index for index, pair in enumerate(PAIRS)}


class Tight4PermutationTest(unittest.TestCase):
    def test_every_triangle_pendant_orientation(self) -> None:
        # Unique minimizer encoded by tight triangle 0-1-2 and pendant 2-3.
        base_x = (2, 3, 4, 5)
        base_weights = (6, 8, 9, 12, 14, 20)
        base_active = (0, 1, 3, 5)
        for permutation in itertools.permutations(range(4)):
            weights = [0] * 6
            for old_index, (old_i, old_j) in enumerate(PAIRS):
                new_pair = frozenset((permutation[old_i], permutation[old_j]))
                weights[PAIR_INDEX[new_pair]] = base_weights[old_index]
            active = tuple(
                sorted(
                    PAIR_INDEX[
                        frozenset((permutation[PAIRS[index][0]], permutation[PAIRS[index][1]]))
                    ]
                    for index in base_active
                )
            )
            solved = coordinates(tuple(weights), active, precision=100)
            expected = [Decimal(0)] * 4
            for old_vertex, new_vertex in enumerate(permutation):
                expected[new_vertex] = Decimal(base_x[old_vertex])
            self.assertEqual(tuple(expected), solved)
            self.assertLessEqual(maximum_deficit(tuple(weights), solved), Decimal(0))


if __name__ == "__main__":
    unittest.main()
