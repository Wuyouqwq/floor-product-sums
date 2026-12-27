"""Search three radical square classes and a targeted three-class tail family.

This extends `mixed_radical_scan.py` from two KKT-style components to three.
All scores are exact.  Algebraic costs are ordered with 80-digit Decimal
arithmetic, so the output is appropriate for candidate discovery but is not a
symbolic proof of cost ordering.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from math_ai.patterns.mixed_radical_scan import (
    backbone_at_decimal_cost,
    classical_at_decimal_cost,
    floor_sqrt_ratio,
    generate as generate_two,
    isqrt,
    squarefree,
    sqrt_decimal,
)
from math_ai.patterns.parametric_families import scan as scan_parametric


@dataclass(frozen=True, slots=True)
class Candidate:
    score: int
    cost: Decimal
    expression: str
    family: str
    parameters: str


def homogeneous_three(a: int, b: int, c: int, r: int, s: int, u: int) -> Candidate:
    score = (
        a * r * (r - 1) // 2
        + b * s * (s - 1) // 2
        + c * u * (u - 1) // 2
        + isqrt(a * b) * r * s
        + isqrt(a * c) * r * u
        + isqrt(b * c) * s * u
    )
    cost = (
        Decimal(r) * sqrt_decimal(a) + Decimal(s) * sqrt_decimal(b) + Decimal(u) * sqrt_decimal(c)
    )
    return Candidate(
        score,
        cost,
        f"{r}*sqrt({a})+{s}*sqrt({b})+{u}*sqrt({c})",
        "three_homogeneous_radicals",
        f"a={a},b={b},c={c},r={r},s={s},u={u}",
    )


def sqrt5_tail_three(b: int, c: int, r: int, s: int, u: int) -> Candidate:
    # (sqrt(5)^r, sqrt(b)^s, sqrt(c)^u, 2/sqrt(5)).
    score = (
        5 * r * (r - 1) // 2
        + b * s * (s - 1) // 2
        + c * u * (u - 1) // 2
        + isqrt(5 * b) * r * s
        + isqrt(5 * c) * r * u
        + isqrt(b * c) * s * u
        + 2 * r
        + floor_sqrt_ratio(4 * b, 5) * s
        + floor_sqrt_ratio(4 * c, 5) * u
    )
    cost = (
        Decimal(r) * sqrt_decimal(5)
        + Decimal(s) * sqrt_decimal(b)
        + Decimal(u) * sqrt_decimal(c)
        + Decimal(2) / sqrt_decimal(5)
    )
    return Candidate(
        score,
        cost,
        f"{r}*sqrt(5)+{s}*sqrt({b})+{u}*sqrt({c})+2/sqrt(5)",
        "sqrt5_tail_plus_two_radicals",
        f"b={b},c={c},r={r},s={s},u={u}",
    )


def generate(t_max: Decimal, radical_max: int) -> list[Candidate]:
    radicals = [n for n in range(1, radical_max + 1) if squarefree(n)]
    retained: list[Candidate] = []
    for ia, a in enumerate(radicals):
        for ib in range(ia):
            b = radicals[ib]
            for ic in range(ib):
                c = radicals[ic]
                for r in range(1, int(t_max / sqrt_decimal(a)) + 1):
                    remaining_r = t_max - Decimal(r) * sqrt_decimal(a)
                    for s in range(1, int(remaining_r / sqrt_decimal(b)) + 1):
                        remaining = remaining_r - Decimal(s) * sqrt_decimal(b)
                        for u in range(1, int(remaining / sqrt_decimal(c)) + 1):
                            candidate = homogeneous_three(a, b, c, r, s, u)
                            if (
                                candidate.score > 100
                                and candidate.score > classical_at_decimal_cost(candidate.cost)
                            ):
                                retained.append(candidate)

    # Targeted follow-up to the successful M381/M1893 component.  The third
    # radical c is required to differ from both 5 and b.
    for b in radicals:
        if b == 5:
            continue
        for c in radicals:
            if c in (5, b):
                continue
            tail_cost = Decimal(2) / sqrt_decimal(5)
            for r in range(1, int((t_max - tail_cost) / sqrt_decimal(5)) + 1):
                remaining_r = t_max - tail_cost - Decimal(r) * sqrt_decimal(5)
                for s in range(1, int(remaining_r / sqrt_decimal(b)) + 1):
                    remaining = remaining_r - Decimal(s) * sqrt_decimal(b)
                    for u in range(1, int(remaining / sqrt_decimal(c)) + 1):
                        candidate = sqrt5_tail_three(b, c, r, s, u)
                        if candidate.score > 100 and candidate.score > classical_at_decimal_cost(
                            candidate.cost
                        ):
                            retained.append(candidate)
    unique = {(c.score, c.expression): c for c in retained}
    return list(unique.values())


FIELDS = [
    "score",
    "cost",
    "cost_expression",
    "family",
    "parameters",
    "status",
    "generalized_backbone_score",
    "surplus_over_generalized",
    "source",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=Decimal, default=Decimal(100))
    parser.add_argument("--radical-max", type=int, default=15)
    parser.add_argument("--out-prefix", type=Path, default=Path("multi"))
    args = parser.parse_args()
    candidates = generate(args.t_max, args.radical_max)
    candidates.sort(key=lambda c: (c.cost, -c.score, c.expression))

    prior_points: list[tuple[Decimal, int]] = []
    for row in scan_parametric(float(args.t_max)):
        prior_points.append(
            (
                Decimal(int(row["cost_numerator"])) / sqrt_decimal(int(row["cost_denominator"])),
                int(row["score"]),
            )
        )
    for candidate in generate_two(args.t_max, args.radical_max):
        prior_points.append((candidate.cost, candidate.score))
    prior_points.sort()
    prior_index = 0
    prior_score = -1
    multi_score = -1
    rows: list[dict[str, object]] = []
    frontier: list[dict[str, object]] = []

    i = 0
    while i < len(candidates):
        j = i + 1
        while j < len(candidates) and abs(candidates[j].cost - candidates[i].cost) < Decimal(
            "1e-60"
        ):
            j += 1
        group = candidates[i:j]
        cost = group[0].cost
        while prior_index < len(prior_points) and prior_points[prior_index][0] <= cost:
            prior_score = max(prior_score, prior_points[prior_index][1])
            prior_index += 1
        backbone = backbone_at_decimal_cost(cost)[0]
        group_best = max(c.score for c in group)
        for candidate in group:
            row = {
                "score": candidate.score,
                "cost": str(candidate.cost),
                "cost_expression": candidate.expression,
                "family": candidate.family,
                "parameters": candidate.parameters,
                "status": "heuristic_prediction",
                "generalized_backbone_score": backbone,
                "surplus_over_generalized": candidate.score - backbone,
                "source": "three-component radical scan",
            }
            rows.append(row)
            if candidate.score == group_best and group_best > max(
                backbone, prior_score, multi_score
            ):
                frontier.append(row)
        multi_score = max(multi_score, group_best)
        i = j

    for suffix, selected in (("_all.csv", rows), ("_frontier.csv", frontier)):
        path = args.out_prefix.with_name(args.out_prefix.name + suffix)
        with _ws.output_path(path).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(selected)
    print(f"retained {len(rows)} classical-beating three-component constructions")
    print(f"new events beyond one/two-component families: {len(frontier)}")
    for row in frontier:
        print(
            f"M={row['score']:5d} cost={Decimal(str(row['cost'])):.12f} "
            f"{row['cost_expression']} surplus_generalized={row['surplus_over_generalized']}"
        )


if __name__ == "__main__":
    main()
