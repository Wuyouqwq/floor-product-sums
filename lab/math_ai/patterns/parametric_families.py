"""Scan two-level-plus-tail families suggested by the M<=100 and grid data.

The family list is deliberately empirical.  Output rows are exact feasible
constructions but their frontier status is heuristic: an unsearched family or
general real optimizer may dominate them.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from math_ai.patterns.family_envelope import (
    common_denominator_pair_score as pair_score,
    generalized_backbone_at_cost,
)


@dataclass(frozen=True, slots=True)
class Template:
    name: str
    denominator: int
    high: int
    middle: int | None
    tail: tuple[int, ...]
    source: str


TEMPLATES = (
    Template("rational_tail_2over3", 36, 12, 9, (4,), "M37,M67"),
    Template("rational_tail_4over3", 36, 12, 9, (8,), "M212"),
    Template("sqrt3_half_tail", 12, 6, 4, (3,), "M58,M93"),
    Template("sqrt5_quarter_tail", 80, 20, 16, (5,), "M157"),
    Template("threshold_19_over_sqrt180", 180, 30, 19, (12,), "M381"),
    Template("d5_block_3_2", 5, 5, None, (3, 2), "M31,M331"),
    Template("d6_tail5_split", 6, 6, None, (3, 2), "M534"),
    Template("d6_compatible_blocks", 6, 6, None, (4, 3, 3, 2), "M8,M38"),
    Template("d6_tail10_split_A", 6, 6, None, (4, 3, 3), "M785,M1901"),
    Template("d6_tail10_split_B", 6, 6, None, (3, 3, 2, 2), "M785,M1901"),
)


def template_counts(template: Template, high_count: int, middle_count: int = 0) -> dict[int, int]:
    """Return the merged numerator multiplicities for one template point."""
    if high_count < 0 or middle_count < 0:
        raise ValueError("template multiplicities must be nonnegative")
    if template.middle is None and middle_count:
        raise ValueError(f"template {template.name} has no middle block")
    counts: dict[int, int] = defaultdict(int)
    if high_count:
        counts[template.high] += high_count
    if template.middle is not None and middle_count:
        counts[template.middle] += middle_count
    for value in template.tail:
        counts[value] += 1
    return dict(sorted(counts.items(), reverse=True))


def template_values(
    template: Template, high_count: int, middle_count: int = 0
) -> tuple[tuple[int, int], ...]:
    return tuple(template_counts(template, high_count, middle_count).items())


def template_cost_numerator(template: Template, high_count: int, middle_count: int = 0) -> int:
    return sum(
        value * count for value, count in template_values(template, high_count, middle_count)
    )


def template_score(template: Template, high_count: int, middle_count: int = 0) -> int:
    return pair_score(template_values(template, high_count, middle_count), template.denominator)


def canonical_parts(values: tuple[tuple[int, int], ...]) -> tuple[int, ...]:
    return tuple(sorted((v for v, count in values for _ in range(count)), reverse=True))


def scan(t_max: float) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for template in TEMPLATES:
        tail_sum = sum(template.tail)
        r_max = int((t_max * math.sqrt(template.denominator) - tail_sum) // template.high)
        for r in range(0, r_max + 1):
            if template.middle is None:
                s_values = (0,)
            else:
                remaining = t_max * math.sqrt(template.denominator) - tail_sum - r * template.high
                s_values = range(0, max(-1, int(remaining // template.middle)) + 1)
            for s in s_values:
                values = template_values(template, r, s)
                if sum(count for _, count in values) < 2:
                    continue
                numerator = sum(value * count for value, count in values)
                if numerator / math.sqrt(template.denominator) > t_max + 1e-12:
                    continue
                score = pair_score(values, template.denominator)
                generalized, generalized_d, generalized_q = generalized_backbone_at_cost(
                    numerator, template.denominator
                )
                parts = canonical_parts(values)
                parameters = f"r={r}" + (f",s={s}" if template.middle is not None else "")
                rows.append(
                    {
                        "score": score,
                        "cost_numerator": numerator,
                        "cost_denominator": template.denominator,
                        "cost_squared": Fraction(numerator * numerator, template.denominator),
                        "cost": numerator / math.sqrt(template.denominator),
                        "family": template.name,
                        "parameters": parameters,
                        "status": "known_range_support" if score <= 100 else "heuristic_prediction",
                        "source": template.source,
                        "generalized_backbone_score": generalized,
                        "generalized_backbone_d": generalized_d,
                        "generalized_backbone_q": generalized_q,
                        "surplus_over_generalized": score - generalized,
                        "parts": ",".join(map(str, parts)),
                    }
                )
    unique: dict[tuple[object, ...], dict[str, object]] = {}
    for row in rows:
        key = (row["score"], row["cost_squared"], row["parts"])
        unique[key] = row
    return list(unique.values())


FIELDS = [
    "score",
    "cost_numerator",
    "cost_denominator",
    "cost_squared",
    "cost",
    "family",
    "parameters",
    "status",
    "source",
    "generalized_backbone_score",
    "generalized_backbone_d",
    "generalized_backbone_q",
    "surplus_over_generalized",
    "parts",
]


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            cooked = dict(row)
            square = cooked["cost_squared"]
            assert isinstance(square, Fraction)
            cooked["cost_squared"] = f"{square.numerator}/{square.denominator}"
            writer.writerow(cooked)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=float, default=100.0)
    parser.add_argument("--out-prefix", type=Path, default=Path("parametric"))
    args = parser.parse_args()
    rows = scan(args.t_max)
    rows.sort(key=lambda r: (r["cost_squared"], -int(r["score"]), str(r["parts"])))

    beating = [r for r in rows if int(r["surplus_over_generalized"]) > 0]
    grouped: dict[Fraction, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[row["cost_squared"]].append(row)
    frontier: list[dict[str, object]] = []
    previous_family_score = -1
    for cost_squared in sorted(grouped):
        group = grouped[cost_squared]
        group_best = max(int(r["score"]) for r in group)
        generalized = max(int(r["generalized_backbone_score"]) for r in group)
        if group_best > max(generalized, previous_family_score):
            frontier.extend(r for r in group if int(r["score"]) == group_best)
        previous_family_score = max(previous_family_score, group_best)

    all_path = args.out_prefix.with_name(args.out_prefix.name + "_all.csv")
    beating_path = args.out_prefix.with_name(args.out_prefix.name + "_beats_generalized.csv")
    frontier_path = args.out_prefix.with_name(args.out_prefix.name + "_frontier.csv")
    write_rows(all_path, rows)
    write_rows(beating_path, beating)
    write_rows(frontier_path, frontier)
    print(f"generated {len(rows)} exact constructions")
    print(f"{len(beating)} beat the generalized homogeneous-tail backbone at their own cost")
    print(f"{len(frontier)} types lie on the combined heuristic family envelope")
    for row in frontier:
        if int(row["score"]) > 100:
            print(
                f"M={row['score']:5d} cost={row['cost']:.10g} {row['family']} "
                f"{row['parameters']} surplus={row['surplus_over_generalized']}"
            )


if __name__ == "__main__":
    main()
