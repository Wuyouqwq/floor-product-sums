import unittest

from math_ai.core.multiradical_search import generate


class MultiRadicalTests(unittest.TestCase):
    def test_y43_family_is_generated_with_exact_score(self):
        rows = generate(5, 70, 50)
        matches = [row for row in rows if {row.a, row.b} == {1, 2} and row.score == 1893]
        self.assertTrue(any({row.r, row.s} == {2, 43} for row in matches))


if __name__ == "__main__":
    unittest.main()
