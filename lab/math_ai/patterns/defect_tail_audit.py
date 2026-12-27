"""Quantify the empirical ``bounded exceptional tail block`` phenomenon.

For a common-denominator construction, the main part is the most frequent
integer numerator and the defect count is the number of all other parts.  The
definition is intentionally mechanical; it does not assert that the mode is
the mathematically canonical bulk component.

Two samples are kept separate:

1. all common-denominator platform representatives in final_v2;
2. the streaming envelope of the explicitly listed parametric templates.

The second sample can be extended cheaply beyond M=10000, but the template
alphabet was itself discovered empirically.  Its boundedness is supporting
evidence, not an unbiased test of the conjecture.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import heapq
import json
from collections import Counter
from dataclasses import asdict
from decimal import Decimal
from pathlib import Path

from math_ai.patterns.mixed_family_stream import ParamState, parametric_heap, parametric_value
from math_ai.patterns.io import iter_jsonl_rows
from math_ai.patterns.parametric_families import TEMPLATES, template_counts
from math_ai.patterns.shapes import IntegerShape as Shape, summarize_integer_multiplicities


def shape_from_counts(counts: dict[int, int]) -> Shape:
    return summarize_integer_multiplicities(counts)


def state_counts(state: ParamState) -> dict[int, int]:
    template = TEMPLATES[state.template_index]
    return template_counts(template, state.r, state.s)


def scan_parametric(t_max: Decimal) -> list[dict[str, object]]:
    heap, serial = parametric_heap(t_max)
    best_score = -1
    rows: list[dict[str, object]] = []
    while heap:
        cost, _, state = heapq.heappop(heap)
        group: list[ParamState] = [state]
        while heap and abs(heap[0][0] - cost) < Decimal("1e-60"):
            _, _, tied = heapq.heappop(heap)
            group.append(tied)
        for current in group:
            if current.s < current.s_max:
                nxt = ParamState(
                    current.template_index,
                    current.r,
                    current.s + 1,
                    current.s_max,
                )
                next_cost, _, _ = parametric_value(nxt)
                heapq.heappush(heap, (next_cost, serial, nxt))
                serial += 1
        values = [(current, *parametric_value(current)[1:]) for current in group]
        group_best = max(score for _, score, _ in values)
        if group_best <= best_score:
            continue
        for current, score, source in values:
            if score != group_best:
                continue
            template = TEMPLATES[current.template_index]
            counts = state_counts(current)
            if sum(counts.values()) < 2:
                continue
            shape = shape_from_counts(counts)
            rows.append(
                {
                    "score": score,
                    "cost": str(cost),
                    "family": template.name,
                    "parameters": f"r={current.r},s={current.s}",
                    "status": "visible_in_recorded_parametric_envelope",
                    "cost_numerator": sum(part * count for part, count in counts.items()),
                    "cost_denominator": template.denominator,
                    "r": current.r,
                    "s": current.s,
                    "fixed_tail": ",".join(map(str, template.tail)),
                    **asdict(shape),
                    "source": source,
                }
            )
        best_score = max(best_score, group_best)
    return rows


def final_v2_summary(path: Path) -> dict[str, object]:
    by_denominator: dict[str, dict[str, int]] = {}
    max_defect = -1
    max_distinct_types = 0
    max_defect_examples: list[dict[str, object]] = []
    common_platform_count = 0
    for row in iter_jsonl_rows(path):
        construction = row["construction"]
        if construction.get("kind") != "common_denominator":
            continue
        counts = dict(Counter(map(int, construction["parts"])))
        shape = shape_from_counts(counts)
        defect_count = shape.defect_count
        common_platform_count += 1
        denominator = str(int(construction["denominator"]))
        denominator_stats = by_denominator.setdefault(
            denominator,
            {"platform_count": 0, "max_defect_count": -1, "max_distinct_types": 0},
        )
        denominator_stats["platform_count"] += 1
        denominator_stats["max_defect_count"] = max(
            denominator_stats["max_defect_count"], defect_count
        )
        denominator_stats["max_distinct_types"] = max(
            denominator_stats["max_distinct_types"], shape.distinct_types
        )
        max_distinct_types = max(max_distinct_types, shape.distinct_types)
        example = {
            "score": int(row["candidate_score"]),
            "denominator": int(construction["denominator"]),
            "method": row["method"],
            "source": row["source"],
            **asdict(shape),
        }
        if defect_count > max_defect:
            max_defect = defect_count
            max_defect_examples = [example]
        elif defect_count == max_defect:
            max_defect_examples.append(example)

    if not common_platform_count:
        raise ValueError(f"no common-denominator platforms found in {path}")
    return {
        "common_platform_count": common_platform_count,
        "max_defect_count": max_defect,
        "max_distinct_types": max_distinct_types,
        "by_denominator": {key: by_denominator[key] for key in sorted(by_denominator, key=int)},
        "max_defect_examples": max_defect_examples,
        "definition": "defect_count = support - multiplicity of deterministic modal numerator",
    }


FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "cost_numerator",
    "cost_denominator",
    "r",
    "s",
    "fixed_tail",
    "support",
    "distinct_types",
    "main_part",
    "main_multiplicity",
    "defect_count",
    "signature",
    "source",
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=Decimal, default=Decimal(1000))
    parser.add_argument(
        "--final-states",
        type=Path,
        default=Path("research/frontier/merged_m10000/final_v2/final_frontier_states.jsonl"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/defect_tail_t1000.csv"),
    )
    args = parser.parse_args()
    rows = scan_parametric(args.t_max)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    by_family: dict[str, dict[str, object]] = {}
    for family in sorted({str(row["family"]) for row in rows}):
        group = [row for row in rows if row["family"] == family]
        by_family[family] = {
            "event_count": len(group),
            "max_defect_count": max(int(row["defect_count"]) for row in group),
            "max_distinct_types": max(int(row["distinct_types"]) for row in group),
            "max_r": max(int(row["r"]) for row in group),
            "max_s": max(int(row["s"]) for row in group),
            "observed_s_values": sorted({int(row["s"]) for row in group}),
            "fixed_tail": sorted({str(row["fixed_tail"]) for row in group}),
        }
    summary = {
        "t_max": str(args.t_max),
        "parametric_visible_event_count": len(rows),
        "parametric_max_defect_count": max(int(row["defect_count"]) for row in rows),
        "parametric_max_distinct_types": max(int(row["distinct_types"]) for row in rows),
        "parametric_by_family": by_family,
        "final_v2": final_v2_summary(args.final_states),
        "bias_warning": (
            "The parametric templates have fixed empirical alphabets/tails, so this is not "
            "an unbiased exclusion of larger defect blocks."
        ),
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
