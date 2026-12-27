from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import itertools
import math
import unittest
from unittest.mock import patch

from math_ai.core.component_mix_search import Component, combine, search
from math_ai.core.surd_cost import SurdCost, floor_grid_product
from math_ai.theory import _n7_shared
from math_ai.theory._n7_shared import (
    canonical_status,
    complete_graph_edges,
    status_automorphisms,
)


def _reference_component_mix_search(
    components, t_max, max_tailed_components, baseline_rows, precision
):
    """Brute-force small-instance oracle using a cost-to-score event table."""
    retained = {}
    pair_count = 0
    radicals = sorted(components)
    for left_index, left_d in enumerate(radicals):
        for right_d in radicals[left_index + 1 :]:
            for left_cost, left in components[left_d]:
                for right_cost, right in components[right_d]:
                    if right_cost > t_max - left_cost:
                        break
                    if int(left.tailed) + int(right.tailed) > max_tailed_components:
                        continue
                    pair_count += 1
                    candidate = combine(left, right)
                    cost = candidate.cost.decimal(precision)
                    best_baseline = max(
                        (
                            score
                            for baseline_cost, score, _ in baseline_rows
                            if baseline_cost <= cost
                        ),
                        default=-1,
                    )
                    if candidate.score <= best_baseline:
                        continue
                    key = candidate.cost.key()
                    previous = retained.get(key)
                    if previous is None or candidate.score > previous[0]:
                        retained[key] = (candidate.score, candidate.cost, [candidate.description])
                    elif (
                        candidate.score == previous[0] and candidate.description not in previous[2]
                    ):
                        previous[2].append(candidate.description)

    events: dict[Decimal, list[int]] = {}
    for cost, score, _ in baseline_rows:
        events.setdefault(cost, []).append(score)

    costs_by_key = {}
    candidates_by_cost: dict[Decimal, list[tuple[object, int]]] = {}
    for key, (score, surd, _) in retained.items():
        cost = surd.decimal(precision)
        costs_by_key[key] = cost
        events.setdefault(cost, []).append(score)
        candidates_by_cost.setdefault(cost, []).append((key, score))

    visible = []
    prior = -1
    for cost in sorted(events):
        best = max(events[cost])
        if best > prior:
            visible.extend(key for key, score in candidates_by_cost.get(cost, ()) if score == best)
            prior = best

    rows = []
    for key in sorted(visible, key=costs_by_key.__getitem__):
        score, surd, witnesses = retained[key]
        rows.append(
            {
                "score": score,
                "cost": str(costs_by_key[key]),
                "cost_expression": surd.expression(),
                "cost_terms": [
                    {"radicand": d, "numerator": c.numerator, "denominator": c.denominator}
                    for d, c in surd.terms
                ],
                "witness_count": len(witnesses),
                "witnesses": witnesses,
                "source": "two_exact_kkt_components",
                "status": "heuristic_global_frontier_candidate",
            }
        )
    return pair_count, rows


def _reference_permuted_status(status, permutation, edges):
    edge_index = {edge: index for index, edge in enumerate(edges)}
    relabeled = []
    for u, v in edges:
        source_edge = tuple(sorted((permutation[u], permutation[v])))
        relabeled.append(status[edge_index[source_edge]])
    return tuple(relabeled)


def _normalized_rows(result):
    pair_count, rows = result
    return pair_count, sorted(
        rows,
        key=lambda row: (
            row["cost"],
            row["score"],
            row["cost_expression"],
            tuple(row["witnesses"]),
        ),
    )


class ComponentMixOptimizationTests(unittest.TestCase):
    def test_bucketing_matches_small_brute_force_oracle(self) -> None:
        precision = 50
        by_radical = {
            2: (Component(2, 2), Component(2, 3), Component(2, 2, 2, 1)),
            3: (Component(3, 2), Component(3, 3)),
        }
        components = {
            d: [(component.cost.decimal(precision), component) for component in rows]
            for d, rows in by_radical.items()
        }
        baseline = [(Decimal(0), -1, "empty-seed")]
        arguments = (components, Decimal(20), 2, baseline, precision)

        actual = search(*arguments)
        expected = _reference_component_mix_search(*arguments)

        self.assertEqual(actual, expected)
        self.assertEqual(actual[0], 6)
        self.assertEqual([row["score"] for row in actual[1]], [13, 21, 23, 33])
        self.assertEqual([row["witness_count"] for row in actual[1]], [1, 2, 1, 2])

    def test_decimal_ties_keep_the_existing_grouping_semantics(self) -> None:
        precision = 1
        by_radical = {
            2: (Component(2, 2), Component(2, 3), Component(2, 2, 2, 1)),
            3: (Component(3, 2), Component(3, 3)),
        }
        components = {
            d: [(component.cost.decimal(precision), component) for component in rows]
            for d, rows in by_radical.items()
        }
        baseline = [(Decimal(0), -1, "empty-seed")]
        arguments = (components, Decimal(20), 2, baseline, precision)

        self.assertEqual(
            _normalized_rows(search(*arguments)),
            _normalized_rows(_reference_component_mix_search(*arguments)),
        )


class ExactArithmeticOracleTests(unittest.TestCase):
    def test_surd_constructors_preserve_exact_squared_values(self) -> None:
        for denominator in range(1, 31):
            for numerator in range(0, 31):
                grid_cost = SurdCost.from_grid(numerator, denominator)
                rational_sqrt = SurdCost.from_sqrt_fraction(Fraction(numerator, denominator))
                if numerator == 0:
                    self.assertEqual(grid_cost.terms, ())
                    self.assertEqual(rational_sqrt.terms, ())
                    continue

                self.assertEqual(len(grid_cost.terms), 1)
                radicand, coefficient = grid_cost.terms[0]
                self.assertEqual(
                    coefficient * coefficient * radicand,
                    Fraction(numerator * numerator, denominator),
                )

                self.assertEqual(len(rational_sqrt.terms), 1)
                radicand, coefficient = rational_sqrt.terms[0]
                self.assertEqual(
                    coefficient * coefficient * radicand,
                    Fraction(numerator, denominator),
                )

    def test_grid_product_floor_matches_inequality_oracle(self) -> None:
        for p in range(1, 13):
            for q in range(1, 13):
                for d in range(1, 13):
                    for e in range(1, 13):
                        scaled_square = (p * q) ** 2
                        expected = 0
                        while (expected + 1) ** 2 * d * e <= scaled_square:
                            expected += 1
                        self.assertEqual(floor_grid_product(p, d, q, e), expected)

        p = 10**40 + 123
        q = 10**35 + 7
        self.assertEqual(floor_grid_product(p, 7, q, 7), p * q // 7)


class SharedGraphMappingOptimizationTests(unittest.TestCase):
    def test_every_k7_cached_edge_map_matches_independent_relabeling(self) -> None:
        n = 7
        edges = complete_graph_edges(n)
        status = tuple((index * 7 + 3) % 4 for index in range(len(edges)))
        permutations = tuple(itertools.permutations(range(n)))
        positions = _n7_shared._complete_graph_permutation_indices(n)

        self.assertEqual(len(positions), math.factorial(n))
        actual_statuses = tuple(
            tuple(status[position] for position in source_positions)
            for source_positions in positions
        )
        expected_statuses = tuple(
            _reference_permuted_status(status, permutation, edges) for permutation in permutations
        )
        self.assertEqual(actual_statuses, expected_statuses)
        self.assertEqual(canonical_status(status, n), min(expected_statuses))
        self.assertEqual(
            status_automorphisms(status, n),
            tuple(
                permutation
                for permutation, relabeled in zip(permutations, expected_statuses)
                if relabeled == status
            ),
        )

    def test_canonical_status_exhaustive_small_oracle_and_cache_boundary(self) -> None:
        n = 4
        edges = complete_graph_edges(n)
        all_permutations = tuple(itertools.permutations(range(n)))
        for status in itertools.product(range(3), repeat=len(edges)):
            expected_statuses = tuple(
                _reference_permuted_status(status, permutation, edges)
                for permutation in all_permutations
            )
            self.assertEqual(canonical_status(status, n), min(expected_statuses))
            self.assertEqual(
                status_automorphisms(status, n),
                tuple(
                    permutation
                    for permutation, relabeled in zip(all_permutations, expected_statuses)
                    if relabeled == status
                ),
            )

        self.assertEqual(_n7_shared._complete_graph_permutation_indices(8), ())
        with patch.object(_n7_shared, "_complete_graph_permutation_indices", return_value=()):
            status = (1, 1, 0, 1, 0, 0)
            self.assertEqual(
                canonical_status(status, n),
                min(
                    _reference_permuted_status(status, permutation, edges)
                    for permutation in all_permutations
                ),
            )


class PooledShapesTests(unittest.TestCase):
    def test_growth_table_matches_possible_residues(self):
        from math_ai.theory.prices import H
        from math_ai.theory.three_counts import _growth_class

        for d in (2, 3, 5, 6, 7):
            possible = set()
            for b in range(1, 2*d*d):
                if not b % d:
                    continue
                for u in range(2*d*d):
                    j = b*u % d
                    loss = u * (b*(b-d) + (u-1)*(b*b % d))
                    h, rem = divmod(loss + j*(d-j), 2*d)
                    self.assertFalse(rem)
                    possible.add((j, h % d))
            for j, h in itertools.product(range(d), repeat=2):
                p = 200*d + j
                expected = 0 if (j, h) == (0, 0) else 1 if (j, h) in possible else 2
                self.assertEqual(_growth_class((d, p), H(d, p) - h), expected)
        self.assertEqual(_growth_class(None, 381), 3)

    def test_histogram_has_same_counts_with_or_without_classes(self):
        from math_ai.theory.three_counts import sampler_histograms

        grouped = sampler_histograms((1000,), by_class=True)[1000]
        self.assertEqual([r[:4] for r in grouped], sampler_histograms((1000,))[1000])
        self.assertTrue(all(sum(r[4:]) == r[1] for r in grouped))
        self.assertEqual([sum(r[0]*r[i] for r in grouped) for i in range(4, 8)],
                         [3419, 1298, 229, 32])

    def test_root_two_exceptions(self):
        from math_ai.theory.three_shapes import _plate, _templates, _SCALE

        # 同价的相邻三分，限三种大小后有完全不同的组数。
        p = 106
        tables = {2: _templates(2, p, p*p - 2*p - 4*2712)}
        rows = list(_plate(2, p, 2712, 2714, tables))
        self.assertEqual([(m, len(es), min(es)) for m, es, ls in rows],
                         [(2712, 56, 2), (2713, 1, 14), (2714, 68, 1)])
        self.assertEqual(rows[1][2], [9*_SCALE//2])

    def test_exact_medians_and_mixed_price(self):
        from math_ai.theory.three_counts import sampler_histograms
        from math_ai.theory.three_shapes import _small, _SCALE, pooled_medians

        small = {1: ["2", 1, [([1, 1], 1)]],
                 2: ["2√2", 2, [([2, 2], 2), ([2, 1, 1], 2)]]}
        hist = sampler_histograms((1, 2), by_class=True)
        rows = pooled_medians(small, hist)
        self.assertEqual(rows[1][0][5:], [1, 0, 1, 1])
        self.assertEqual(rows[2][-1][5:], [2, 0, 2, 1])
        mixed = [([(2, 2)]*15 + [(5, 5)]*3 + [(2, 5)], 0)]
        self.assertEqual(list(_small(mixed)), [(4, 5*_SCALE)])


if __name__ == "__main__":
    unittest.main()
