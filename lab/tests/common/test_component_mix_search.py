import unittest

from math_ai.core.component_mix_search import Component, combine


class ComponentMixTests(unittest.TestCase):
    def test_template_kkt_condition(self):
        self.assertTrue(Component(5, 3, 2, 1).has_template_kkt_certificate())
        self.assertFalse(Component(5, 2, 4, 3).has_template_kkt_certificate())
        self.assertTrue(Component(6, 1, 3, 2).has_template_kkt_certificate())
        self.assertTrue(Component(4, 2, 2, 5).has_template_kkt_certificate())
        self.assertFalse(Component(6, 1, 2, 2).has_template_kkt_certificate())

    def test_m381(self):
        candidate = combine(Component(5, 3, 2, 1), Component(2, 15))
        self.assertEqual(candidate.score, 381)
        self.assertEqual(candidate.cost.expression(), "(15)*sqrt(2)+(17/5)*sqrt(5)")

    def test_m3487(self):
        candidate = combine(Component(1, 79), Component(5, 2, 3, 1))
        self.assertEqual(candidate.score, 3487)
        self.assertEqual(candidate.cost.expression(), "79+(13/5)*sqrt(5)")

    def test_m2710(self):
        candidate = combine(Component(3, 39), Component(6, 2, 3, 2))
        self.assertEqual(candidate.score, 2710)
        self.assertEqual(candidate.cost.expression(), "(39)*sqrt(3)+(3)*sqrt(6)")


if __name__ == "__main__":
    unittest.main()
