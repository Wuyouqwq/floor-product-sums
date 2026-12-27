from __future__ import annotations

from fractions import Fraction
import itertools
import json
from pathlib import Path
import tempfile
import unittest

from math_ai.theory._io import iter_jsonl, read_json, write_json, write_jsonl
from math_ai.theory._n7_allocations import allocation_certificate
from math_ai.theory._n7_shared import (
    canonical_status,
    complete_graph_edges,
    complete_graph_edge_index,
    compositions,
    edge_mask,
    permuted_status,
    status_automorphisms,
)


class N7SharedGraphHelpersTest(unittest.TestCase):
    def test_edge_order_and_masks(self) -> None:
        self.assertEqual(
            complete_graph_edges(4),
            ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)),
        )
        index = complete_graph_edge_index(4)
        self.assertEqual(edge_mask(((3, 0), (0, 3)), 4), 1 << index[(0, 3)])
        with self.assertRaises(ValueError):
            edge_mask(((1, 1),), 4)

    def test_canonical_status_is_relabeling_invariant(self) -> None:
        status = (1, 1, 1, 1, 1, 0)
        expected = canonical_status(status, 4)
        for permutation in itertools.permutations(range(4)):
            relabeled = permuted_status(status, permutation, 4)
            self.assertEqual(canonical_status(relabeled, 4), expected)
        self.assertEqual(len(status_automorphisms(status, 4)), 4)

    def test_ordered_compositions_cover_exactly_the_expected_vectors(self) -> None:
        actual = list(compositions(2, 3))
        self.assertEqual(
            actual,
            [
                (0, 0, 2),
                (0, 1, 1),
                (0, 2, 0),
                (1, 0, 1),
                (1, 1, 0),
                (2, 0, 0),
            ],
        )
        self.assertTrue(all(sum(row) == 2 for row in actual))


class N7AllocationCertificateTest(unittest.TestCase):
    def test_one_edge_exact_lower_bound_stays_below_the_analytic_minimum(self) -> None:
        bound = allocation_certificate(
            2,
            [(0, 1, 2)],
            (True, True),
            denominator=10**6,
            radical_scale=10**24,
        )
        self.assertIsInstance(bound, Fraction)
        self.assertLess(bound, 2 * 2**0.5)
        self.assertGreater(float(bound), 2.82)

    def test_invalid_allocation_problem_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            allocation_certificate(
                2,
                [(0, 0, 2)],
                (True, True),
                denominator=10**6,
                radical_scale=10**24,
            )


class TheoryJsonHelpersTest(unittest.TestCase):
    def test_json_roundtrip_and_payload_identity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "result.json"
            value = {"z": [1, 2], "a": "plain"}
            payload = write_json(path, value, indent=2, sort_keys=True, trailing_newline=True)
            self.assertEqual(path.read_text(encoding="utf-8"), payload + "\n")
            self.assertEqual(read_json(path), value)

    def test_jsonl_streaming_and_line_error(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "rows.jsonl"
            self.assertEqual(
                write_jsonl(path, ({"i": 0}, {"i": 1})),
                2,
            )
            self.assertEqual(list(iter_jsonl(path)), [{"i": 0}, {"i": 1}])
            path.write_text('{"i": 0}\nnot-json\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "line 2"):
                list(iter_jsonl(path))


if __name__ == "__main__":
    unittest.main()
