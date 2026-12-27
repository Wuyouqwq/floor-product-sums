from __future__ import annotations

import unittest
from pathlib import Path
from unittest.mock import patch

from math_ai.patterns.family_envelope import (
    classical_score_at_cost,
    common_denominator_pair_score,
    generalized_backbone_at_cost,
    h,
    homogeneous_tail_score,
)
from math_ai.patterns.mixed_radical_scan import make_candidate
from math_ai.patterns.io import iter_csv_rows
from math_ai.patterns.mixed_gap_skeleton_scan import run as run_mixed_gap_native
from math_ai.patterns.parametric_families import (
    TEMPLATES,
    template_cost_numerator,
    template_score,
    template_values,
)
from math_ai.patterns.pell_collision_predict import fundamental_pell
from math_ai import workspace as _ws


class FamilyTests(unittest.TestCase):
    def test_compressed_pair_score_matches_expansion_and_validates_boundary(self) -> None:
        values = ((5, 2), (3, 1), (2, 2))
        expanded = (5, 5, 3, 2, 2)
        explicit = sum(
            expanded[i] * expanded[j] // 6
            for i in range(len(expanded))
            for j in range(i + 1, len(expanded))
        )
        self.assertEqual(common_denominator_pair_score(values, 6), explicit)
        self.assertEqual(common_denominator_pair_score(((6, 2),), 6), 6)
        with self.assertRaises(ValueError):
            common_denominator_pair_score(((1, 1),), 0)

    def test_parametric_template_helpers_preserve_fixed_tail(self) -> None:
        template = next(t for t in TEMPLATES if t.name == "rational_tail_2over3")
        values = template_values(template, 2, 3)
        self.assertEqual(template_cost_numerator(template, 2, 3), sum(v * n for v, n in values))
        expanded = tuple(v for v, n in values for _ in range(n))
        self.assertEqual(
            template_score(template, 2, 3),
            sum(
                expanded[i] * expanded[j] // template.denominator
                for i in range(len(expanded))
                for j in range(i + 1, len(expanded))
            ),
        )

    def test_streams_real_gzip_catalog_input_without_materializing(self) -> None:
        if not (_ws.project_root() / "data/catalog.json").is_file():
            self.skipTest("未附历史数据目录，跳过真实压缩表的流式读取检查")
        # This archived input is genuinely gzip-backed in data/catalog.json.
        path = "patterns/mixed_t200_tail4_all.csv"
        entry = _ws.catalog()["entries"][_ws.logical_key(path)]
        self.assertEqual(entry["storage"], "gzip")
        with patch.object(
            _ws, "input_path", side_effect=AssertionError("gzip text stream should not materialize")
        ):
            rows = iter_csv_rows(path)
            try:
                first = next(rows)
            finally:
                rows.close()
        self.assertTrue(first)

    def test_native_scan_wrapper_uses_workspace_paths_and_build_helper(self) -> None:
        with (
            patch(
                "math_ai.patterns.mixed_gap_skeleton_scan.build_source",
                return_value=Path("build/native/test.exe"),
            ) as build,
            patch.object(
                _ws, "source_path", return_value=Path("native/patterns/mixed_gap_skeleton_scan.cpp")
            ) as source_path,
            patch.object(_ws, "input_path", return_value=Path("cache/template.csv")) as input_path,
            patch.object(
                _ws, "output_path", return_value=Path("runs/test/patterns/out.csv")
            ) as output_path,
            patch("math_ai.patterns.mixed_gap_skeleton_scan.subprocess.run") as run_process,
        ):
            run_mixed_gap_native(
                Path("research/results/templates.csv"), Path("research/patterns/out.csv"), 4
            )
        build.assert_called_once_with(Path("native/patterns/mixed_gap_skeleton_scan.cpp"))
        source_path.assert_called_once_with("research/patterns/mixed_gap_skeleton_scan.cpp")
        input_path.assert_called_once_with(Path("research/results/templates.csv"))
        output_path.assert_called_once_with(Path("research/patterns/out.csv"))
        args = run_process.call_args.args[0]
        self.assertEqual(args[-2:], ["--s-max", "4"])
        self.assertEqual(args[1], "--input")
        self.assertEqual(Path(args[2]), Path("cache/template.csv"))
        self.assertEqual(args[3], "--out")
        self.assertEqual(Path(args[4]), Path("runs/test/patterns/out.csv"))
        self.assertTrue(run_process.call_args.kwargs["check"])

    def test_classical_formulas(self) -> None:
        self.assertEqual(h(1, 5), 10)
        self.assertEqual(h(2, 8), 12)
        self.assertEqual(h(3, 8), 7)
        self.assertEqual(h(3, 12), 18)

    def test_known_exception_surpluses(self) -> None:
        # (score, numerator, denominator) for exact costs L/sqrt(D).
        known = [
            (8, 12, 6),
            (31, 20, 5),
            (37, 58, 36),
            (38, 24, 6),
            (58, 41, 12),
            (67, 76, 36),
            (93, 51, 12),
        ]
        for score, numerator, denominator in known:
            with self.subTest(score=score):
                self.assertGreater(score, classical_score_at_cost(numerator, denominator))

    def test_recorded_families_stop_beating_classic(self) -> None:
        # First parameters after the observed exceptional instances.
        self.assertLessEqual(128, classical_score_at_cost(42, 6))  # G_5
        self.assertLessEqual(85, classical_score_at_cost(85, 36))  # R_5
        self.assertLessEqual(136, classical_score_at_cost(61, 12))  # H_7

    def test_generalized_backbone_detects_d5(self) -> None:
        self.assertEqual(homogeneous_tail_score(5, 49), 216)
        score, d, q = generalized_backbone_at_cost(49, 5)
        self.assertEqual((score, d, q), (216, 5, 49))

    def test_mixed_radical_discoveries(self) -> None:
        self.assertEqual(make_candidate(5, 2, 6, 6, 0).score, 213)
        self.assertEqual(make_candidate(5, 2, 3, 15, 2).score, 381)
        self.assertEqual(make_candidate(5, 2, 4, 22, 2).score, 786)
        self.assertEqual(make_candidate(5, 2, 3, 39, 2).score, 1893)
        self.assertEqual(make_candidate(5, 2, 6, 233, 0).score, 58325)

    def test_first_d7_backbone_event_score(self) -> None:
        self.assertEqual(homogeneous_tail_score(7, 1648), 193170)

    def test_pell_collision_recurrence(self) -> None:
        self.assertEqual(fundamental_pell(6), (5, 2))
        # (109,89) on 3/2 costs has residual -1 and maps to (1079,881).
        a, b = 109, 89
        next_a, next_b = 5 * a + 3 * 2 * b, 2 * 2 * a + 5 * b
        self.assertEqual((next_a, next_b), (1079, 881))
        self.assertEqual(2 * a * a - 3 * b * b, -1)
        self.assertEqual(2 * next_a * next_a - 3 * next_b * next_b, -1)


if __name__ == "__main__":
    unittest.main()
