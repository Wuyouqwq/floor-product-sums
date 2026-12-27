from __future__ import annotations

from dataclasses import replace
from fractions import Fraction
import itertools
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from math_ai.certificates.fixed_graph_runner_support import (
    load_range_checkpoint,
    write_json_checkpoint,
)
from math_ai.certificates.fixed_n9_integer_budget_core import (
    EDGE_INDEX,
    PROFILES,
    Q4_K40,
    Q4_K41,
    Q5_K49,
    Q5_K50,
    IntegerBudgetProfile,
    audit_witnesses,
    check_int64_witness_bound,
    integer_triangle_delta,
    pair_cell_checks,
    parse_q4_generator_log,
    parse_q5_generator_log,
    shifted_matrix_count,
    three_block_partitions,
    validate_residual_batch,
    validate_residual_file,
)


def tiny_profile(
    *, budget: int, target: int, base: int, height: int, name: str = "test"
) -> IntegerBudgetProfile:
    return IntegerBudgetProfile(
        name=name,
        budget=budget,
        target=target,
        low=0,
        high=height,
        base=base,
        height=height,
        shifted_matrices=1,
        residual_rows=1,
        cut_limit=(budget * budget - 80 * base) // 4,
        residual_file="residual.bin",
        witness_file="witness.npy",
        generator_log="generator.log",
        residual_sha256="0" * 64,
        generator_kind="test",
    )


def legacy_triangle_square(weights: tuple[int, int, int]) -> Fraction | None:
    """The pre-refactor Fraction formula retained as a small oracle."""

    p, q, r = weights
    if min(weights) <= 0:
        return None
    pq, pr, qr = p * q, p * r, q * r
    if pq + pr < qr or pq + qr < pr or pr + qr < pq:
        return None
    return Fraction((pq + pr + qr) ** 2, p * q * r)


class N9IntegerBudgetCoreTests(unittest.TestCase):
    def test_finite_profiles_reproduce_generator_counts_and_pair_cells(self) -> None:
        for profile in PROFILES.values():
            with self.subTest(profile=profile.name):
                profile.check_definition()
                self.assertEqual(
                    shifted_matrix_count(profile.height, profile.target),
                    profile.shifted_matrices,
                )
                checks = pair_cell_checks(profile)
                self.assertGreater(checks["lower_gap"] ** 2, checks["radical_square_bound"])
                self.assertGreater(checks["upper_gap"] ** 2, checks["radical_square_bound"])

        self.assertEqual(Q4_K40.cut_limit, Q4_K41.cut_limit)
        self.assertEqual((Q5_K49.cut_limit, Q5_K50.cut_limit), (60, 65))
        bad_interval = replace(Q5_K49, low=30)
        with self.assertRaises(ValueError):
            pair_cell_checks(bad_interval)

    def test_generator_log_profiles_are_distinct_and_exact(self) -> None:
        q4_log = "matrices=3 residual=2\nhistogram=1:1,2:1,3:1"
        profile = replace(Q4_K40, shifted_matrices=3, residual_rows=2, cut_limit=2)
        parsed = parse_q4_generator_log(q4_log, profile)
        self.assertEqual(parsed["matrix_count"], 3)
        self.assertEqual(parsed["residual_count"], 2)
        self.assertEqual(parsed["histogram"], {1: 1, 2: 1, 3: 1})
        with self.assertRaises(ValueError):
            parse_q4_generator_log(q4_log, Q5_K49)

        q5_log = (
            "height=5 target=95 cut_limit=60 nodes=7 " "completed_residual_leaves=4 cut_prunes=3"
        )
        tiny_q5 = replace(Q5_K49, shifted_matrices=1, residual_rows=4)
        parsed_q5 = parse_q5_generator_log(q5_log, tiny_q5)
        self.assertEqual(parsed_q5["nodes"], 7)
        self.assertEqual(parsed_q5["residual_rows"], 4)
        with self.assertRaises(ValueError):
            parse_q5_generator_log(q5_log, Q5_K50)

    def test_residual_matrix_valid_invalid_and_cut_boundary(self) -> None:
        empty_profile = tiny_profile(budget=2, target=0, base=0, height=0)
        valid = np.zeros((1, 36), dtype=np.uint8)
        validate_residual_batch(valid, empty_profile)
        validate_residual_file(valid, empty_profile, batch_size=1)

        with self.assertRaisesRegex(ValueError, "shape"):
            validate_residual_batch(np.zeros((1, 35), dtype=np.uint8), empty_profile)

        wrong_sum_profile = tiny_profile(budget=2, target=0, base=0, height=1)
        wrong_sum = np.zeros((1, 36), dtype=np.uint8)
        wrong_sum[0, EDGE_INDEX[(0, 1)]] = 1
        with self.assertRaisesRegex(ValueError, "wrong total"):
            validate_residual_batch(wrong_sum, wrong_sum_profile)

        non_shifted_profile = tiny_profile(budget=4, target=1, base=0, height=1)
        non_shifted = np.zeros((1, 36), dtype=np.uint8)
        non_shifted[0, EDGE_INDEX[(0, 2)]] = 1
        with self.assertRaisesRegex(ValueError, "monotonicity"):
            validate_residual_batch(non_shifted, non_shifted_profile)

        over_height = np.zeros((1, 36), dtype=np.uint8)
        over_height[0, EDGE_INDEX[(0, 1)]] = 2
        with self.assertRaisesRegex(ValueError, "bounds"):
            validate_residual_batch(over_height, non_shifted_profile)

        cut_profile = tiny_profile(budget=1, target=1, base=0, height=1)
        cut_violator = np.zeros((1, 36), dtype=np.uint8)
        cut_violator[0, EDGE_INDEX[(0, 1)]] = 1
        with self.assertRaisesRegex(ValueError, "cut limit"):
            validate_residual_batch(cut_violator, cut_profile)

        with self.assertRaisesRegex(ValueError, "expected residual shape"):
            validate_residual_file(valid, empty_profile, expected_rows=2)

    def test_exact_kkt_and_integer_delta_match_legacy_fraction_formula(self) -> None:
        for weights in itertools.product(range(5), repeat=3):
            for budget in range(1, 6):
                with self.subTest(weights=weights, budget=budget):
                    valid, delta = integer_triangle_delta(weights, budget)
                    old_square = legacy_triangle_square(weights)
                    self.assertEqual(valid, old_square is not None)
                    expected_delta = (
                        weights[0] * weights[1] + weights[0] * weights[2] + weights[1] * weights[2]
                    ) ** 2 - budget**2 * weights[0] * weights[1] * weights[2]
                    self.assertEqual(delta, expected_delta)
                    if old_square is not None:
                        self.assertEqual(delta > 0, old_square > budget**2)

        self.assertEqual(integer_triangle_delta((1, 1, 1), 3), (True, 0))
        self.assertEqual(integer_triangle_delta((1, 1, 1), 2), (True, 5))
        self.assertEqual(integer_triangle_delta((1, 1, 1), 4), (True, -7))
        self.assertEqual(integer_triangle_delta((1, 2, 3), 1)[0], False)

    def test_witness_audit_matches_old_integer_formula(self) -> None:
        labels = three_block_partitions()
        balanced = next(
            index
            for index, row in enumerate(labels)
            if sorted(row.count(block) for block in range(3)) == [3, 3, 3]
        )
        profile = tiny_profile(budget=20, target=0, base=5, height=0)
        residual = np.zeros((1, 36), dtype=np.uint8)
        witness = np.asarray([balanced], dtype=np.int16)
        actual = audit_witnesses(residual, witness, profile, batch_size=1)

        pair_counts = []
        for pair in ((0, 1), (0, 2), (1, 2)):
            pair_counts.append(
                sum(
                    tuple(sorted((labels[balanced][i], labels[balanced][j]))) == pair
                    for i, j in EDGE_INDEX
                )
            )
        old_weights = tuple(profile.base * count for count in pair_counts)
        old_square = legacy_triangle_square(old_weights)
        self.assertIsNotNone(old_square)
        p, q, r = old_weights
        old_delta = (p * q + p * r + q * r) ** 2 - profile.budget**2 * p * q * r
        self.assertEqual(actual["rows"], 1)
        self.assertEqual(actual["unique_partition_count"], 1)
        self.assertEqual(actual["minimum_integer_square_delta"], old_delta)

    def test_int64_preflight_proves_profiles_and_rejects_oversized_bounds(self) -> None:
        for profile in PROFILES.values():
            with self.subTest(profile=profile.name):
                self.assertEqual(
                    check_int64_witness_bound(profile),
                    profile.base * 36 + profile.target,
                )

        oversized = tiny_profile(budget=2**32, target=1, base=0, height=1, name="oversized")
        with self.assertRaises(OverflowError):
            check_int64_witness_bound(oversized)

    def test_witness_audit_rejects_out_of_profile_residual(self) -> None:
        labels = three_block_partitions()
        balanced = next(
            index
            for index, row in enumerate(labels)
            if sorted(row.count(block) for block in range(3)) == [3, 3, 3]
        )
        profile = tiny_profile(budget=20, target=0, base=5, height=1)
        residual = np.zeros((1, 36), dtype=np.uint8)
        residual[0, EDGE_INDEX[(0, 1)]] = 1
        witness = np.asarray([balanced], dtype=np.int16)
        with self.assertRaisesRegex(ValueError, "wrong total"):
            audit_witnesses(residual, witness, profile, batch_size=1)

    def test_atomic_checkpoint_uses_workspace_output_location(self) -> None:
        old_root = os.environ.get("MATH_AI_PROJECT_ROOT")
        old_run = os.environ.get("MATH_AI_RUN_DIR")
        try:
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                os.environ["MATH_AI_PROJECT_ROOT"] = str(root)
                run = root / "runs" / "test-run"
                os.environ["MATH_AI_RUN_DIR"] = str(run)
                logical = root / "research" / "verify" / "checkpoint.json"
                written = write_json_checkpoint(logical, {"minimum_M": 1, "maximum_M": 2})
                self.assertEqual(written, run / "verify" / "checkpoint.json")
                self.assertTrue(written.is_file())
                self.assertFalse((run / "verify" / "checkpoint.json.tmp").exists())
                restored = load_range_checkpoint(
                    logical,
                    minimum=1,
                    maximum=2,
                    initial={"minimum_M": 1, "maximum_M": 2, "rows": []},
                )
                self.assertEqual(restored["maximum_M"], 2)
        finally:
            if old_root is None:
                os.environ.pop("MATH_AI_PROJECT_ROOT", None)
            else:
                os.environ["MATH_AI_PROJECT_ROOT"] = old_root
            if old_run is None:
                os.environ.pop("MATH_AI_RUN_DIR", None)
            else:
                os.environ["MATH_AI_RUN_DIR"] = old_run


if __name__ == "__main__":
    unittest.main()
