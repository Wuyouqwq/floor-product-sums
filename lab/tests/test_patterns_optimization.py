from __future__ import annotations

import heapq
import unittest
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from unittest.mock import patch

from math_ai.patterns import (
    defect_tail_audit,
    mixed_adjacency_systematic_audit as adjacency,
    mixed_radical_scan,
    mixed_squareclass_finite_exception_scan as finite_scan,
    mixed_squareclass_template_scan as template_scan,
    x4_d2_adjacency_predict as x4,
)


class PatternOptimizationTests(unittest.TestCase):
    def test_adjacency_stream_matches_materialized_reference(self):
        predicted = [r for r in range(9, 31_624) if adjacency.a6_half_shift_window(r)]
        rows = []
        for index, r in enumerate(predicted):
            score = r * r - r + 3
            rows.append(
                {
                    "kind": "mixed_radical_types",
                    "candidate_score": score,
                    "range_start": score,
                    "cost_decimal": "0",
                    "cost_expression": f"A6(r={r})",
                    "construction": {
                        "types": [
                            {"coordinate": {"kind": "sqrt", "radicand": 5}, "multiplicity": 6},
                            {
                                "coordinate": {"kind": "sqrt", "radicand": 2},
                                "multiplicity": r - 9,
                            },
                        ]
                    },
                }
            )
            next_m = score + 1
            gap = Decimal(index % 7 + 1) / Decimal(100)
            rows.append(
                {
                    "kind": "common_denominator_levels",
                    "candidate_score": next_m,
                    "range_start": next_m,
                    "cost_decimal": str(adjacency.lower_bound(next_m) + gap),
                    "cost_expression": f"{next_m}/sqrt(2)",
                    "construction": {
                        "denominator": 2,
                        "levels": [
                            {"part": 2, "multiplicity": r},
                            {"part": 1, "multiplicity": 1},
                        ],
                    },
                }
            )
        # This mixed-to-mixed transition exercises the former unbounded event list's
        # separate maximum-with-mixed-successor result.
        rows.extend(
            [
                {
                    "kind": "mixed_radical_types",
                    "candidate_score": 10,
                    "range_start": 10,
                    "cost_decimal": "0",
                    "cost_expression": "X4 example",
                    "construction": {
                        "types": [
                            {"coordinate": {"kind": "sqrt", "radicand": 5}, "multiplicity": 4},
                            {"coordinate": {"kind": "sqrt", "radicand": 2}, "multiplicity": 4},
                            {
                                "coordinate": {
                                    "kind": "rational_over_sqrt",
                                    "radicand": 5,
                                    "numerator": 2,
                                },
                                "multiplicity": 1,
                            },
                        ]
                    },
                },
                {
                    "kind": "mixed_radical_types",
                    "candidate_score": 11,
                    "range_start": 11,
                    "cost_decimal": str(adjacency.lower_bound(11) + Decimal("0.9")),
                    "cost_expression": "other mixed",
                    "construction": {
                        "types": [
                            {
                                "coordinate": {
                                    "kind": "rational_over_sqrt",
                                    "radicand": 5,
                                    "numerator": 1,
                                },
                                "multiplicity": 1,
                            }
                        ]
                    },
                },
            ]
        )
        expected = _legacy_rank_transitions(rows)
        consumed = 0

        def one_pass():
            nonlocal consumed
            for row in rows:
                consumed += 1
                yield row

        a6_result, transition_result = adjacency.analyze_frontier(one_pass())
        self.assertEqual(consumed, len(rows))
        self.assertEqual(a6_result["r_values"], predicted)
        self.assertEqual(a6_result["count_M_le_1e9"], 34)
        self.assertEqual(transition_result, expected)

    def test_d7_style_frontier_probe_uses_only_one_row_of_lookahead(self):
        predicted = [8, 9]
        target_score = 8 * 8 - 2 * 8 + 3
        good = _x4_row(target_score, 8)
        rows = [
            {
                "kind": "mixed_radical_types",
                "candidate_score": target_score,
                "construction": {"types": []},
            },
            {
                "kind": "common_denominator_levels",
                "candidate_score": target_score + 1,
                "construction": {},
            },
            good,
            {
                "kind": "common_denominator_levels",
                "candidate_score": target_score + 1,
                "range_start": target_score + 1,
                "construction": {
                    "denominator": 2,
                    "levels": [{"part": 2, "multiplicity": 8}],
                },
            },
        ]
        rows.extend(
            [
                {"candidate_score": 99, "construction": {}},
                _x4_row(9 * 9 - 2 * 9 + 3, 9),
                {
                    "kind": "common_denominator_levels",
                    "candidate_score": 9 * 9 - 2 * 9 + 4,
                    "range_start": 9 * 9 - 2 * 9 + 4,
                    "construction": {
                        "denominator": 2,
                        "levels": [{"part": 2, "multiplicity": 9}],
                    },
                },
            ]
        )
        by_score = {int(row["candidate_score"]): i for i, row in enumerate(rows)}
        reference = {}
        for r in predicted:
            score = r * r - 2 * r + 3
            i = by_score.get(score, -1)
            reference[r] = (
                i >= 0 and i + 1 < len(rows) and x4._is_x4_successor(rows[i], rows[i + 1], r)
            )
        consumed = 0

        def one_pass():
            nonlocal consumed
            for row in rows:
                consumed += 1
                yield row

        self.assertEqual(x4.audit_frontier_rows(predicted, one_pass()), reference)
        self.assertEqual(consumed, len(rows))

    def test_d7_duplicate_targets_keep_the_last_row_behavior(self):
        r = 8
        score = r * r - 2 * r + 3
        target = _x4_row(score, r)
        successor = {
            "kind": "common_denominator_levels",
            "candidate_score": score + 1,
            "range_start": score + 1,
            "construction": {
                "denominator": 2,
                "levels": [{"part": 2, "multiplicity": r}],
            },
        }

        # The second target row is at EOF, so the old score-index map selected it
        # and reported no successor, even though an earlier duplicate had one.
        self.assertEqual(
            x4.audit_frontier_rows([r], [target, successor, target]),
            {r: False},
        )
        # Consecutive equal-score rows likewise use the last target as the source.
        self.assertEqual(
            x4.audit_frontier_rows([r], [target, target, successor]),
            {r: True},
        )

    def test_defect_summary_matches_grouped_reference_without_retaining_rows(self):
        rows = [
            {
                "construction": {
                    "kind": "common_denominator",
                    "denominator": 2,
                    "parts": [3, 3, 1],
                },
                "candidate_score": 7,
                "method": "a",
                "source": "one",
            },
            {"construction": {"kind": "mixed_radical_types"}},
            {
                "construction": {
                    "kind": "common_denominator",
                    "denominator": 2,
                    "parts": [2, 2, 2, 1],
                },
                "candidate_score": 9,
                "method": "b",
                "source": "two",
            },
            {
                "construction": {
                    "kind": "common_denominator",
                    "denominator": 3,
                    "parts": [1, 1, 1, 1, 1],
                },
                "candidate_score": 11,
                "method": "c",
                "source": "three",
            },
        ]
        expected = _legacy_defect_summary(rows)
        with patch.object(defect_tail_audit, "iter_jsonl_rows", return_value=iter(rows)):
            actual = defect_tail_audit.final_v2_summary(Path("synthetic.jsonl"))
        self.assertEqual(actual, expected)

    def test_finite_squareclass_merge_accepts_a_single_pass_common_stream(self):
        template = finite_scan.Template(
            a=1,
            b=2,
            k=1,
            tail_d=0,
            tail_c=0,
            cross=1,
            u=0,
            constant=1,
            own_slope_loss=0,
            own_constant_advantage=1,
            own_n_max=3,
        )
        common = [(0.0, 0), (1.5, 3), (1.0 + 2**0.5, 5), (3.0, 7), (5.0, 11)]
        expected = _legacy_finite_merge([template], common)
        yielded = 0

        def one_pass():
            nonlocal yielded
            for row in common:
                yielded += 1
                yield row

        actual = finite_scan.merge([template], one_pass())
        self.assertEqual(actual[:3], expected)
        self.assertEqual(actual[3], len(common))
        self.assertEqual(yielded, len(common))

    def test_template_squareclass_merge_accepts_a_single_pass_common_stream(self):
        template = template_scan.Template(
            a=1,
            b=2,
            k=1,
            tail_denominator=0,
            tail_numerator=0,
            cross_ab=1,
            tail_variable_weight=0,
            tail_fixed_weight=0,
            constant_score=1,
            eta=0.0,
            own_db_surplus=1,
        )
        common = [
            (0.0, 0, 1, ""),
            (1.5, 3, 1, ""),
            (1.0 + 2**0.5, 5, 1, ""),
            (3.0, 7, 1, ""),
            (5.0, 11, 1, ""),
        ]
        yielded = 0

        def one_pass():
            nonlocal yielded
            for row in common:
                yielded += 1
                yield row

        with patch.object(template_scan, "n_limit", return_value=3):
            expected = _legacy_template_merge([template], common)
            actual = template_scan.merge([template], one_pass())
        self.assertEqual(actual[:3], expected)
        self.assertEqual(actual[3], len(common))
        self.assertEqual(yielded, len(common))

    def test_empty_frontier_inputs_raise_clear_errors(self):
        with self.assertRaisesRegex(ValueError, "common frontier input is empty"):
            finite_scan.merge([], iter(()))
        with self.assertRaisesRegex(ValueError, "common frontier input is empty"):
            template_scan.merge([], iter(()))
        with patch.object(defect_tail_audit, "iter_jsonl_rows", return_value=iter(())):
            with self.assertRaisesRegex(ValueError, "no common-denominator platforms"):
                defect_tail_audit.final_v2_summary(Path("empty.jsonl"))

    def test_mixed_radical_generation_matches_previous_deduplication_order(self):
        limit = Decimal(20)
        expected = _legacy_mixed_generate(limit, 8, 2)
        actual = mixed_radical_scan.generate(limit, 8, 2)
        self.assertEqual(actual, expected)


def _legacy_rank_transitions(rows):
    groups = defaultdict(list)
    all_events = []
    for previous, successor in zip(rows, rows[1:]):
        if previous["kind"] != "mixed_radical_types":
            continue
        m = int(successor["range_start"])
        gap = adjacency.construction_cost(successor) - adjacency.lower_bound(m)
        source, target = adjacency.mixed_signature(previous), adjacency.common_signature(successor)
        event = {
            "source": source,
            "successor": target,
            "M": m,
            "gap": str(gap),
            "previous_expression": previous["cost_expression"],
            "successor_expression": successor["cost_expression"],
        }
        groups[(source, target)].append(event)
        all_events.append(event)
    maxima = []
    for (source, target), events in groups.items():
        best = max(events, key=lambda event: Decimal(str(event["gap"])))
        maxima.append({"count": len(events), **best})
    maxima.sort(key=lambda event: Decimal(str(event["gap"])), reverse=True)
    all_events.sort(key=lambda event: Decimal(str(event["gap"])), reverse=True)
    mixed_successors = [
        event for event in all_events if not str(event["successor"]).startswith("common_")
    ]
    limit = adjacency.SQRT2 - Decimal("0.5")
    return {
        "transition_count": len(all_events),
        "group_maxima_ranked": maxima,
        "top_30_events": all_events[:30],
        "maximum_with_mixed_successor": mixed_successors[0] if mixed_successors else None,
        "events_exceeding_sqrt2_minus_half": sum(
            Decimal(str(event["gap"])) > limit for event in all_events
        ),
        "interpretation": (
            "Within the completed candidate union, no mixed->common, mixed->mixed, "
            "or mixed->rich-tail successor transition exceeds sqrt(2)-1/2.  This "
            "is an exhaustive observation for the union, not a global theorem."
        ),
    }


def _legacy_defect_summary(rows):
    records = []
    for row in rows:
        construction = row["construction"]
        if construction.get("kind") != "common_denominator":
            continue
        counts = dict(Counter(map(int, construction["parts"])))
        shape = defect_tail_audit.shape_from_counts(counts)
        records.append(
            {
                "score": int(row["candidate_score"]),
                "denominator": int(construction["denominator"]),
                "method": row["method"],
                "source": row["source"],
                **defect_tail_audit.asdict(shape),
            }
        )
    by_denominator = {}
    for d in sorted({int(row["denominator"]) for row in records}):
        group = [row for row in records if int(row["denominator"]) == d]
        by_denominator[str(d)] = {
            "platform_count": len(group),
            "max_defect_count": max(int(row["defect_count"]) for row in group),
            "max_distinct_types": max(int(row["distinct_types"]) for row in group),
        }
    max_defect = max(int(row["defect_count"]) for row in records)
    return {
        "common_platform_count": len(records),
        "max_defect_count": max_defect,
        "max_distinct_types": max(int(row["distinct_types"]) for row in records),
        "by_denominator": by_denominator,
        "max_defect_examples": [row for row in records if int(row["defect_count"]) == max_defect],
        "definition": "defect_count = support - multiplicity of deterministic modal numerator",
    }


def _legacy_finite_merge(templates, common):
    limits = [
        (
            min(finite_scan.score_n_limit(template), template.own_n_max)
            if template.own_n_max is not None
            else finite_scan.score_n_limit(template)
        )
        for template in templates
    ]
    heap = [(common[0][0], 0, 0, 0, common[0][1])]
    for index, template in enumerate(templates):
        if limits[index] >= 1:
            heapq.heappush(heap, (template.cost(1), 1, index, 1, template.score(1)))
    running_score = 0
    counts = Counter()
    summaries = {}
    while heap:
        first = heapq.heappop(heap)
        group = [first]
        group_cost = first[0]
        while heap and abs(heap[0][0] - group_cost) <= finite_scan.TIE_EPS:
            group.append(heapq.heappop(heap))
        best = max(item[4] for item in group)
        if best > running_score:
            for cost, kind, index, n, score in group:
                if kind != 1 or score != best:
                    continue
                template = templates[index]
                signature = template.signature
                counts[signature] += 1
                row = summaries.setdefault(
                    signature,
                    {
                        "signature": list(signature),
                        "known_family": finite_scan.KNOWN_EIGHT.get(signature),
                        "count": 0,
                        "first_n": n,
                        "last_n": n,
                        "first_score": score,
                        "last_score": score,
                        "first_cost": cost,
                        "last_cost": cost,
                        "own_slope_loss": template.own_slope_loss,
                        "own_constant_advantage": template.own_constant_advantage,
                        "own_n_max": template.own_n_max,
                    },
                )
                row["count"] = int(row["count"]) + 1
                row["last_n"] = n
                row["last_score"] = score
                row["last_cost"] = cost
            running_score = best
        for _, kind, index, n, _ in group:
            if kind == 0:
                next_index = index + 1
                if next_index < len(common):
                    cost, score = common[next_index]
                    heapq.heappush(heap, (cost, 0, next_index, 0, score))
            else:
                next_n = n + 1
                if next_n <= limits[index]:
                    template = templates[index]
                    heapq.heappush(
                        heap, (template.cost(next_n), 1, index, next_n, template.score(next_n))
                    )
    return counts, summaries, running_score


def _legacy_template_merge(templates, common):
    limits = [template_scan.n_limit(template) for template in templates]
    heap = [(common[0][0], 0, 0, 0, common[0][1])]
    for index, template in enumerate(templates):
        heapq.heappush(heap, (template.cost(1), 1, index, 1, template.score(1)))
    running_score = 0
    family_counts = Counter()
    new_events = []
    record_envelope = []
    while heap:
        first = heapq.heappop(heap)
        group = [first]
        group_cost = first[0]
        while heap and abs(heap[0][0] - group_cost) <= 5e-10:
            group.append(heapq.heappop(heap))
        best = max(item[4] for item in group)
        if best > running_score:
            record_envelope.append((group_cost, best))
            for cost, kind, index, n, score in group:
                if kind != 1 or score != best:
                    continue
                template = templates[index]
                family_counts[template.signature] += 1
                if best > 1_000_000_000 and template.signature not in template_scan.KNOWN_EIGHT:
                    new_events.append(
                        {
                            "signature": list(template.signature),
                            "parameter": n,
                            "score": score,
                            "cost": cost,
                            "score_jump": score - running_score,
                        }
                    )
            running_score = best
        for _, kind, index, n, _ in group:
            if kind == 0:
                next_index = index + 1
                if next_index < len(common):
                    row = common[next_index]
                    heapq.heappush(heap, (row[0], 0, next_index, 0, row[1]))
            else:
                next_n = n + 1
                if next_n <= limits[index]:
                    template = templates[index]
                    heapq.heappush(
                        heap,
                        (template.cost(next_n), 1, index, next_n, template.score(next_n)),
                    )
    return dict(family_counts), new_events, record_envelope


def _legacy_mixed_generate(t_max, radical_max, tail_max):
    radicals = [n for n in range(1, radical_max + 1) if mixed_radical_scan.squarefree(n)]
    out = []
    for a in radicals:
        for b in radicals:
            if a == b:
                continue
            for c in range(0, a):
                if c == 0 and a < b:
                    continue
                multiplicities = (0,) if c == 0 else range(1, tail_max + 1)
                for m in multiplicities:
                    tail_cost = (
                        Decimal(m * c) / mixed_radical_scan.sqrt_decimal(a) if c else Decimal(0)
                    )
                    for r in range(
                        1,
                        mixed_radical_scan.floor_decimal(
                            (t_max - tail_cost) / mixed_radical_scan.sqrt_decimal(a)
                        )
                        + 1,
                    ):
                        remaining = (
                            t_max - tail_cost - Decimal(r) * mixed_radical_scan.sqrt_decimal(a)
                        )
                        if remaining < mixed_radical_scan.sqrt_decimal(b):
                            break
                        for s in range(
                            1,
                            mixed_radical_scan.floor_decimal(
                                remaining / mixed_radical_scan.sqrt_decimal(b)
                            )
                            + 1,
                        ):
                            candidate = mixed_radical_scan.make_candidate(a, b, r, s, c, m)
                            if (
                                candidate.score > 100
                                and candidate.score
                                > mixed_radical_scan.classical_at_decimal_cost(candidate.cost)
                            ):
                                out.append(candidate)
    unique = {}
    for candidate in out:
        if candidate.c == 0:
            pair = sorted(((candidate.a, candidate.r), (candidate.b, candidate.s)), reverse=True)
            key = (pair[0][0], pair[1][0], pair[0][1], pair[1][1], 0, 0)
        else:
            key = (candidate.a, candidate.b, candidate.r, candidate.s, candidate.c, candidate.m)
        unique[key] = candidate
    return list(unique.values())


def _x4_row(score, r):
    return {
        "kind": "mixed_radical_types",
        "candidate_score": score,
        "range_start": score,
        "construction": {
            "types": [
                {"coordinate": {"kind": "sqrt", "radicand": 5}, "multiplicity": 4},
                {"coordinate": {"kind": "sqrt", "radicand": 2}, "multiplicity": r - 7},
                {
                    "coordinate": {"kind": "rational_over_sqrt", "radicand": 5, "numerator": 2},
                    "multiplicity": 1,
                },
            ]
        },
    }


if __name__ == "__main__":
    unittest.main()
