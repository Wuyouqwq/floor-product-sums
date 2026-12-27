#!/usr/bin/env python3
"""Audit systematic two-homogeneous radical templates against a frontier.

The input template table contains a fixed block ``(sqrt(a))^r`` and a variable
block ``(sqrt(b))^s``.  Every feasible positive integer s is scored exactly;
costs are compared with high-precision Decimal radicals.  The output is a
compact improvement-range audit plus external-candidate JSONL suitable for
``mixed_radical_search.py --external``.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import json
import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path


@dataclass(frozen=True)
class Candidate:
    a: int
    b: int
    r: int
    s: int
    cross: int
    score: int
    cost: Decimal

    @property
    def key(self) -> tuple[int, int, int, int]:
        return self.a, self.b, self.r, self.s

    @property
    def expression(self) -> str:
        return f"{self.r}*sqrt({self.a})+{self.s}*sqrt({self.b})"


def better(candidate: Candidate, old: Candidate | None) -> bool:
    return (
        old is None
        or candidate.cost < old.cost
        or (candidate.cost == old.cost and candidate.key < old.key)
    )


def construction(candidate: Candidate) -> dict[str, object]:
    return {
        "kind": "mixed_radical_types",
        "types": [
            {
                "multiplicity": candidate.r,
                "coordinate": {"kind": "sqrt", "radicand": candidate.a},
            },
            {
                "multiplicity": candidate.s,
                "coordinate": {"kind": "sqrt", "radicand": candidate.b},
            },
        ],
        "type_floor_weights": [
            [0, 0, candidate.a],
            [1, 1, candidate.b],
            [0, 1, candidate.cross],
        ],
        "template_parameters": {
            "a": candidate.a,
            "b": candidate.b,
            "fixed_multiplicity_r": candidate.r,
            "variable_multiplicity_s": candidate.s,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--templates", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--cost-max", type=Decimal, required=True)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)

    baseline_cost: list[Decimal] = []
    with _ws.open_input(args.baseline, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            baseline_cost.append(Decimal(row["cost_decimal"]))
    if len(baseline_cost) != args.m_max + 1:
        raise SystemExit(f"baseline has {len(baseline_cost)} rows, expected {args.m_max + 1}")

    best_reach: list[Candidate | None] = [None] * (args.m_max + 1)
    templates_loaded = 0
    states_scored = 0
    seen_templates: set[tuple[int, int, int]] = set()
    with _ws.open_input(args.templates, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            a, b, r = int(row["a"]), int(row["b"]), int(row["r"])
            key = (a, b, r)
            if key in seen_templates:
                continue
            seen_templates.add(key)
            templates_loaded += 1
            cross = math.isqrt(a * b)
            root_a, root_b = Decimal(a).sqrt(), Decimal(b).sqrt()
            fixed_cost = Decimal(r) * root_a
            if fixed_cost >= args.cost_max:
                continue
            max_s = int(
                ((args.cost_max - fixed_cost) / root_b).to_integral_value(rounding="ROUND_FLOOR")
            )
            fixed_score = a * r * (r - 1) // 2
            for s in range(1, max_s + 1):
                score = fixed_score + b * s * (s - 1) // 2 + cross * r * s
                if score <= 0:
                    continue
                cost = fixed_cost + Decimal(s) * root_b
                candidate = Candidate(a, b, r, s, cross, score, cost)
                states_scored += 1
                reach = min(score, args.m_max)
                if better(candidate, best_reach[reach]):
                    best_reach[reach] = candidate

    best_by_m: list[Candidate | None] = [None] * (args.m_max + 1)
    current: Candidate | None = None
    for m in range(args.m_max, 0, -1):
        candidate = best_reach[m]
        if candidate is not None and better(candidate, current):
            current = candidate
        best_by_m[m] = current

    improving_targets = []
    for m in range(1, args.m_max + 1):
        candidate = best_by_m[m]
        if candidate is not None and candidate.cost < baseline_cost[m]:
            improving_targets.append(m)

    ranges = []
    if improving_targets:
        start = previous = improving_targets[0]
        candidate = best_by_m[start]
        for m in improving_targets[1:]:
            next_candidate = best_by_m[m]
            if (
                m == previous + 1
                and next_candidate is not None
                and candidate is not None
                and next_candidate.key == candidate.key
            ):
                previous = m
                continue
            assert candidate is not None
            ranges.append((start, previous, candidate))
            start = previous = m
            candidate = next_candidate
        assert candidate is not None
        ranges.append((start, previous, candidate))

    range_path = args.out / "improvement_ranges.csv"
    fields = [
        "range_start",
        "range_end",
        "score",
        "cost_decimal",
        "cost_expression",
        "a",
        "b",
        "r",
        "s",
        "baseline_cost_at_start",
        "improvement_at_start",
    ]
    with _ws.output_path(range_path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for start, end, candidate in ranges:
            writer.writerow(
                {
                    "range_start": start,
                    "range_end": end,
                    "score": candidate.score,
                    "cost_decimal": format(candidate.cost, "f"),
                    "cost_expression": candidate.expression,
                    "a": candidate.a,
                    "b": candidate.b,
                    "r": candidate.r,
                    "s": candidate.s,
                    "baseline_cost_at_start": format(baseline_cost[start], "f"),
                    "improvement_at_start": format(baseline_cost[start] - candidate.cost, "f"),
                }
            )

    # Emit every unique visible template state, not only one representative per
    # improvement range.  This makes the audit independently mergeable.
    visible = {}
    for candidate in best_by_m[1:]:
        if candidate is not None:
            visible[candidate.key] = candidate
    external_path = args.out / "template_frontier_candidates.jsonl"
    with _ws.output_path(external_path).open("w", encoding="utf-8", newline="\n") as handle:
        for candidate in sorted(visible.values(), key=lambda item: (item.cost, item.key)):
            handle.write(
                json.dumps(
                    {
                        "score": candidate.score,
                        "cost_decimal": format(candidate.cost, "f"),
                        "cost_expression": candidate.expression,
                        "construction": construction(candidate),
                        "method": "systematic_two_homogeneous_template_probe",
                        "source": args.templates.name,
                        "search_scope": {
                            "templates_sha256": sha256(args.templates),
                            "all_positive_s_under_cost_max": str(args.cost_max),
                        },
                    },
                    separators=(",", ":"),
                )
                + "\n"
            )

    summary = {
        "m_max": args.m_max,
        "cost_max": str(args.cost_max),
        "precision": args.precision,
        "templates": str(args.templates.resolve()),
        "templates_sha256": sha256(args.templates),
        "baseline": str(args.baseline.resolve()),
        "baseline_sha256": sha256(args.baseline),
        "unique_templates_loaded": templates_loaded,
        "states_scored": states_scored,
        "visible_template_candidates": len(visible),
        "improving_target_count": len(improving_targets),
        "improvement_range_count": len(ranges),
        "comparison": "Exact integer scores; high-precision Decimal radical costs.",
    }
    _ws.output_path(args.out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
