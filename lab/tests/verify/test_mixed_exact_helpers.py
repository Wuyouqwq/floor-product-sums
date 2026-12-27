from __future__ import annotations

import unittest
import os
import tempfile
from pathlib import Path
from unittest.mock import patch

from math_ai.certificates._mixed_exact import (
    floor_over_sqrt10,
    floor_ratio_sqrt,
    pairwise_floor_sum,
    partitions_desc,
)
from math_ai.certificates._checkpoint import load_json_checkpoint, write_json_checkpoint
from math_ai import workspace as _ws
from math_ai.certificates.a6_family_gap_audit import direct_small_s
from math_ai.certificates.a6_simultaneous_finite_reduction import MAX_LEFT_L, MAX_RIGHT_K
from math_ai.certificates.b4_r18949_full_grid_proof import common_denominator_filler
from math_ai.certificates.mixed_hole_full_integer_proof import left_within
from math_ai.certificates.exact import partitions_desc as independent_partitions


class MixedExactHelperTests(unittest.TestCase):
    def test_partition_generator_preserves_descending_integer_grid(self) -> None:
        self.assertEqual(len(list(partitions_desc(5))), 7)
        self.assertEqual(
            list(partitions_desc(5, 2)),
            [(2, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1, 1)],
        )
        self.assertEqual(list(partitions_desc(0)), [()])
        with self.assertRaises(ValueError):
            list(partitions_desc(-1))

    def test_exact_ratio_floor_obeys_integer_square_bracket(self) -> None:
        for numerator in range(51):
            for radicand in range(1, 26):
                value = floor_ratio_sqrt(numerator, radicand)
                square = numerator * numerator
                self.assertLessEqual(radicand * value * value, square)
                self.assertLess(square, radicand * (value + 1) * (value + 1))
        self.assertEqual(floor_over_sqrt10(0), 0)
        self.assertEqual(floor_over_sqrt10(30), 9)
        with self.assertRaises(ValueError):
            floor_ratio_sqrt(-1, 10)
        with self.assertRaises(ValueError):
            floor_ratio_sqrt(1, 0)

    def test_partitions_match_independent_enumerator_including_order(self) -> None:
        for total in range(21):
            for maximum in range(total + 1):
                with self.subTest(total=total, maximum=maximum):
                    self.assertEqual(
                        list(partitions_desc(total, maximum)),
                        list(independent_partitions(total, maximum)),
                    )

    def test_partition_depth_is_not_limited_by_python_recursion(self) -> None:
        self.assertEqual(list(partitions_desc(2_000, 1)), [(1,) * 2_000])
        self.assertEqual(list(partitions_desc(1, 0)), [])
        with self.assertRaises(ValueError):
            list(partitions_desc(1, -1))

    def test_ratio_floor_remains_exact_at_large_integer_boundaries(self) -> None:
        for scale in (10**100, 10**300):
            radicand = scale * scale
            for numerator in (scale - 1, scale, scale + 1, 17 * scale - 1, 17 * scale):
                value = floor_ratio_sqrt(numerator, radicand)
                self.assertLessEqual(radicand * value * value, numerator * numerator)
                self.assertLess(numerator * numerator, radicand * (value + 1) ** 2)

    def test_pairwise_floor_sum_matches_the_grid_definition(self) -> None:
        self.assertEqual(pairwise_floor_sum((5, 3, 2), 2), 15)
        self.assertEqual(pairwise_floor_sum((), 2), 0)
        with self.assertRaises(ValueError):
            pairwise_floor_sum((1, 2), 0)

    def test_checkpoint_io_is_atomic_and_run_scoped(self) -> None:
        with (
            tempfile.TemporaryDirectory() as temporary,
            patch.dict(os.environ, {"MATH_AI_RUN_DIR": temporary}),
        ):
            logical = "verify/checkpoint-smoke.json"
            destination = write_json_checkpoint(logical, {"s": 8, "result": "ok"})
            self.assertEqual(destination, Path(temporary) / logical)
            self.assertEqual(load_json_checkpoint(logical), {"s": 8, "result": "ok"})
            self.assertEqual(list(destination.parent.glob("*.tmp")), [])
            self.assertTrue(_ws.data_is_file(logical))
            destination.write_text("{", encoding="utf-8")
            self.assertIsNone(load_json_checkpoint(logical))

    def test_catalog_certificate_is_readable_through_checkpoint_loader(self) -> None:
        if not (_ws.project_root() / "data/catalog.json").is_file():
            self.skipTest("未附历史数据目录，跳过旧证书的读取检查")
        logical = "verify/mixed_hole_full_integer_results.json"
        self.assertTrue(_ws.data_is_file(logical))
        archived = load_json_checkpoint(logical)
        self.assertIsInstance(archived, dict)
        self.assertEqual(archived["full_integer_grid_exact_58324_count"], 0)
        self.assertIn("arbitrary real coordinates", archived["metadata"]["scope_warning"])

    def test_a6_boundary_grid_has_no_s0_minus_one_at_s8(self) -> None:
        left_rows = [(parts, left_within(parts)) for parts in partitions_desc(30)]
        audit = direct_small_s(left_rows, 8)
        self.assertEqual(audit["direct_maximum"], audit["claimed_S0"])
        self.assertEqual(audit["maximum_type_count"], 1)
        self.assertNotIn(str(audit["claimed_S0"] - 1), audit["near_top_histogram"])
        self.assertEqual((MAX_LEFT_L, MAX_RIGHT_K), (4, 10))

    def test_b4_d80_construction_fills_the_fixed_cost_hole(self) -> None:
        witness = common_denominator_filler(18_949)
        self.assertEqual(witness["top_score"], 897_841_530)
        self.assertEqual(witness["score"], witness["top_score"] - 1)
        self.assertEqual(witness["numerator_sum"], 379_030)
        self.assertEqual(witness["denominator"], 80)
        self.assertLess(50 * 50, 16 * 16 * 10)
        with self.assertRaises(ValueError):
            common_denominator_filler(1)


if __name__ == "__main__":
    unittest.main()
