from __future__ import annotations

import argparse
import contextlib
import io
import unittest

from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.certificates.fixed_n5_full_enum_audit import (
    PROFILE_MAXIMUM,
    _profile_maximum,
    main as full_enum_main,
)


class FixedN5IntegerScoreTests(unittest.TestCase):
    def test_five_coordinate_integer_score_matches_pairwise_floor_definition(self) -> None:
        self.assertEqual(integer_floor_pair_score((2, 3, 4, 5, 6), 3), 50)

    def test_integer_score_handles_zero_and_non_five_dimensions(self) -> None:
        self.assertEqual(integer_floor_pair_score((0, 1, 2), 2), 1)
        self.assertEqual(integer_floor_pair_score((), 1), 0)

    def test_integer_score_rejects_invalid_certificate_inputs(self) -> None:
        cases = [((1, -1), 1), ((1, 2), 0), ((1, 2), -1)]
        for numerators, denominator in cases:
            with self.subTest(numerators=numerators, denominator=denominator):
                with self.assertRaises(ValueError):
                    integer_floor_pair_score(numerators, denominator)

    def test_integer_score_rejects_non_integer_inputs(self) -> None:
        with self.assertRaises(TypeError):
            integer_floor_pair_score((1.5, 2), 1)

    def test_profile_parser_and_default_are_explicit(self) -> None:
        self.assertEqual(PROFILE_MAXIMUM, 21)
        self.assertEqual(_profile_maximum("1-23"), 23)
        self.assertEqual(_profile_maximum("49"), 49)
        with self.assertRaises(argparse.ArgumentTypeError):
            _profile_maximum("23-49")

    def test_full_enum_rejects_out_of_range_profile_before_loading_inputs(self) -> None:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            with self.assertRaises(SystemExit) as raised:
                full_enum_main(argv=["--profile", "1-50"])
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("maximum must be in [2, 49]", stderr.getvalue())

    def test_full_enum_rejects_two_profile_selectors_before_loading_inputs(self) -> None:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            with self.assertRaises(SystemExit) as raised:
                full_enum_main(argv=["--max", "21", "--profile", "1-23"])
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("choose either --max or --profile", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
