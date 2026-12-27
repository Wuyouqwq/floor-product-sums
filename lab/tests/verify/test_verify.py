from __future__ import annotations

import unittest
from fractions import Fraction

from math_ai.certificates.scan_scaled_grids import enumerate_grid
from math_ai.certificates.block_template import template_certificate, template_score
from math_ai.certificates.frontier10000_alphabet_audit import (
    compressed_kkt,
    enumerate_count_vectors,
    expand_counts,
)
from math_ai.certificates.exact import (
    compressed_pairwise_floor_score,
    pairwise_floor_score,
    partitions_desc,
    score_count_report,
)
from math_ai.certificates.split_closure import one_splits, score as split_score
from math_ai.certificates.verify_frontier import (
    PLATEAUS,
    audit_plateau,
    cost_key,
    floor_score,
    squarefree_decomposition,
    vector_key,
)


class ExactAuditTests(unittest.TestCase):
    def test_shared_exact_helpers_cover_floor_and_count_boundaries(self) -> None:
        values, counts, denominator = (5, 3, 2), (2, 1, 2), 6
        expanded = tuple(v for v, count in zip(values, counts) for _ in range(count))
        self.assertEqual(
            compressed_pairwise_floor_score(values, counts, denominator),
            pairwise_floor_score(expanded, denominator),
        )
        self.assertEqual(list(partitions_desc(4)), [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)])
        exact = score_count_report({4: 3, 5: 2}, 5)
        self.assertEqual(
            (
                exact["exact_count"],
                exact["above_target_count"],
                exact["maximum_score"],
                exact["overrun"],
            ),
            (2, 0, 5, False),
        )
        overrun = score_count_report({5: 1, 6: 2}, 5)
        self.assertEqual(
            (overrun["exact_count"], overrun["above_target_count"], overrun["overrun"]),
            (1, 2, True),
        )
        absent = score_count_report({1: 2}, 3)
        self.assertEqual(
            (absent["exact_count"], absent["exact_reachable"], absent["overrun"]), (0, False, False)
        )

    def test_candidate_ranges_cover_one_to_one_hundred(self) -> None:
        covered = [m for p in PLATEAUS for m in range(p.lo, p.hi + 1)]
        self.assertEqual(covered, list(range(1, 101)))

    def test_all_representatives_have_claimed_exact_score_and_sum(self) -> None:
        for p in PLATEAUS:
            with self.subTest(M=p.hi):
                self.assertEqual(sum(p.representative), p.L)
                self.assertEqual(floor_score(p.representative, p.d), p.hi)

    def test_special_rational_grids_are_d36(self) -> None:
        p37 = next(p for p in PLATEAUS if p.hi == 37)
        p67 = next(p for p in PLATEAUS if p.hi == 67)
        self.assertEqual((p37.L, p37.d), (58, 36))
        self.assertEqual((p67.L, p67.d), (76, 36))

    def test_equivalent_denominator_scaling_canonicalizes(self) -> None:
        self.assertEqual(cost_key(20, 5), cost_key(40, 20))
        self.assertEqual(vector_key((5, 5, 5, 3, 2), 5), vector_key((10, 10, 10, 6, 4), 20))

    def test_squarefree_decomposition(self) -> None:
        self.assertEqual(squarefree_decomposition(36), (1, 6))
        self.assertEqual(squarefree_decomposition(12), (3, 2))
        self.assertEqual(cost_key(41, 12), (3, Fraction(41, 2)))

    def test_safe_pruning_agrees_with_full_small_grid(self) -> None:
        p = next(p for p in PLATEAUS if p.hi == 18)
        pruned = audit_plateau(p, keep_all=False)
        full = audit_plateau(p, keep_all=True)
        self.assertEqual(pruned["maximum_score_in_grid"], full["maximum_score_in_grid"])
        self.assertEqual(pruned["exact_score_counts"], full["exact_score_counts"])

    def test_m31_second_core_appears_at_scale_two(self) -> None:
        p = next(p for p in PLATEAUS if p.hi == 31)
        types, maximum, _, _ = enumerate_grid(p, 2)
        canonical = {vector_key(q, p.d * 4) for q in types[31]}
        self.assertEqual(maximum, 31)
        self.assertEqual(len(canonical), 2)

    def test_two_level_template_closed_forms(self) -> None:
        cert = template_certificate(a=3, r=4, c=1, s=1)
        self.assertTrue(cert.kkt)
        self.assertEqual(cert.score, 22)
        self.assertEqual(cert.cost_square, Fraction(169, 3))
        self.assertEqual(template_score(5, 6, 2, 6), 147)

    def test_two_level_template_slack_failure(self) -> None:
        # BB is slack and the B mass is too large to be supported by cross edges.
        cert = template_certificate(a=5, r=2, c=2, s=6)
        self.assertFalse(cert.bb_tight)
        self.assertFalse(cert.kkt)

    def test_candidate_alphabet_enumerator_recovers_m216_six_types(self) -> None:
        alphabet = (5, 4, 3, 2, 1)
        exact, maximum, _, _, score_histogram = enumerate_count_vectors(49, 5, alphabet, 216)
        self.assertEqual(maximum, 216)
        self.assertEqual(len(exact), 6)
        self.assertEqual(score_histogram[216], 6)
        self.assertEqual(sum(count for score, count in score_histogram.items() if score > 216), 0)
        for counts in exact:
            q = expand_counts(alphabet, counts)
            self.assertEqual(sum(q), 49)
            self.assertEqual(floor_score(q, 5), 216)
            self.assertTrue(compressed_kkt(alphabet, counts, 5)["exact_symmetric_kkt_certificate"])

    def test_split_children_preserve_score_exactly(self) -> None:
        seed = (Fraction(3), Fraction(3), Fraction(2))
        children = one_splits(seed, 3, 8)
        for child in children:
            self.assertEqual(sum(child), sum(seed))
            self.assertEqual(split_score(child, 3), split_score(seed, 3))


if __name__ == "__main__":
    unittest.main()
