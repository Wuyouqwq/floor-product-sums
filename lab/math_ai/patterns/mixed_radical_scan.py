"""Aggressive scan of two radical components, optionally with one tail.

Vectors have the form

    (sqrt(a)^r, sqrt(b)^s, c/sqrt(a))

for small square-free a,b.  Pair scores are evaluated by exact integer square
root arithmetic; Decimal is used only to order the irrational costs.  Results
are feasible constructions and heuristic frontier predictions, not proofs of
global optimality.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal, ROUND_FLOOR, getcontext
from fractions import Fraction
from math import isqrt
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.parametric_families import scan as scan_parametric

getcontext().prec = 80


def squarefree(n: int) -> bool:
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def floor_sqrt_ratio(numerator: int, denominator: int) -> int:
    q = isqrt(numerator // denominator)
    while (q + 1) * (q + 1) * denominator <= numerator:
        q += 1
    return q


SQRT_CACHE: dict[int, Decimal] = {}


def sqrt_decimal(n: int) -> Decimal:
    if n not in SQRT_CACHE:
        SQRT_CACHE[n] = Decimal(n).sqrt()
    return SQRT_CACHE[n]


def floor_decimal(x: Decimal) -> int:
    return int(x.to_integral_value(rounding=ROUND_FLOOR))


def backbone_at_decimal_cost(cost: Decimal) -> tuple[int, int, int]:
    best, best_d, best_q = -1, 1, 0
    d = 1
    cost_sq = cost * cost
    while True:
        support = floor_decimal(cost / sqrt_decimal(d)) + 1
        upper = floor_decimal(Decimal(support - 1) * cost_sq / Decimal(2 * support))
        if upper <= best:
            break
        q = floor_decimal(cost * sqrt_decimal(d))
        value = homogeneous_tail_score(d, q)
        if value > best:
            best, best_d, best_q = value, d, q
        d += 1
    return best, best_d, best_q


def classical_at_decimal_cost(cost: Decimal) -> int:
    return max(homogeneous_tail_score(d, floor_decimal(cost * sqrt_decimal(d))) for d in (1, 2, 3))


@dataclass(frozen=True, slots=True)
class Mixed:
    a: int
    b: int
    r: int
    s: int
    c: int
    m: int
    score: int
    cost: Decimal

    @property
    def expression(self) -> str:
        terms = [f"{self.r}*sqrt({self.a})", f"{self.s}*sqrt({self.b})"]
        if self.c:
            terms.append(f"{self.m}*{self.c}/sqrt({self.a})")
        return "+".join(terms)


def candidate_key(candidate: Mixed) -> tuple[int, int, int, int, int, int]:
    if candidate.c == 0:
        pair = sorted(((candidate.a, candidate.r), (candidate.b, candidate.s)), reverse=True)
        return pair[0][0], pair[1][0], pair[0][1], pair[1][1], 0, 0
    return (
        candidate.a,
        candidate.b,
        candidate.r,
        candidate.s,
        candidate.c,
        candidate.m,
    )


def make_candidate(a: int, b: int, r: int, s: int, c: int, m: int = 1) -> Mixed:
    cross = isqrt(a * b)
    score = a * r * (r - 1) // 2 + b * s * (s - 1) // 2 + cross * r * s
    cost = Decimal(r) * sqrt_decimal(a) + Decimal(s) * sqrt_decimal(b)
    if c:
        score += m * c * r
        score += m * floor_sqrt_ratio(c * c * b, a) * s
        score += (c * c // a) * m * (m - 1) // 2
        cost += Decimal(m * c) / sqrt_decimal(a)
    return Mixed(a, b, r, s, c, m if c else 0, score, cost)


def generate(t_max: Decimal, radical_max: int, tail_max: int = 1) -> list[Mixed]:
    radicals = [n for n in range(1, radical_max + 1) if squarefree(n)]
    unique: dict[tuple[int, int, int, int, int, int], Mixed] = {}
    for a in radicals:
        for b in radicals:
            if a == b:
                continue
            for c in range(0, a):
                # Without a tail, (a,b) and (b,a) are the same family.
                if c == 0 and a < b:
                    continue
                multiplicities = (0,) if c == 0 else range(1, tail_max + 1)
                for m in multiplicities:
                    tail_cost = Decimal(m * c) / sqrt_decimal(a) if c else Decimal(0)
                    for r in range(1, floor_decimal((t_max - tail_cost) / sqrt_decimal(a)) + 1):
                        remaining = t_max - tail_cost - Decimal(r) * sqrt_decimal(a)
                        if remaining < sqrt_decimal(b):
                            break
                        s_max = floor_decimal(remaining / sqrt_decimal(b))
                        for s in range(1, s_max + 1):
                            candidate = make_candidate(a, b, r, s, c, m)
                            if (
                                candidate.score > 100
                                and candidate.score > classical_at_decimal_cost(candidate.cost)
                            ):
                                unique[candidate_key(candidate)] = candidate
    return list(unique.values())


FIELDS = [
    "score",
    "cost",
    "cost_expression",
    "family",
    "parameters",
    "status",
    "a",
    "b",
    "r",
    "s",
    "c",
    "m",
    "generalized_backbone_score",
    "generalized_backbone_d",
    "generalized_backbone_q",
    "surplus_over_generalized",
    "source",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=Decimal, default=Decimal(100))
    parser.add_argument("--radical-max", type=int, default=15)
    parser.add_argument("--tail-max", type=int, default=1)
    parser.add_argument("--out-prefix", type=Path, default=Path("mixed"))
    args = parser.parse_args()
    candidates = generate(args.t_max, args.radical_max, args.tail_max)

    parametric = scan_parametric(float(args.t_max))
    prior_points = sorted(
        (
            Decimal(int(r["cost_numerator"])) / sqrt_decimal(int(r["cost_denominator"])),
            int(r["score"]),
        )
        for r in parametric
    )
    prior_index = 0
    prior_score = -1

    candidates.sort(key=lambda c: (c.cost, -c.score, c.expression))
    rows: list[dict[str, object]] = []
    frontier: list[dict[str, object]] = []
    mixed_score = -1
    i = 0
    while i < len(candidates):
        j = i + 1
        # Decimal values constructed from the same radicals compare exactly;
        # an 1e-60 window safely groups algebraically equal rearrangements.
        while j < len(candidates) and abs(candidates[j].cost - candidates[i].cost) < Decimal(
            "1e-60"
        ):
            j += 1
        group = candidates[i:j]
        cost = group[0].cost
        while prior_index < len(prior_points) and prior_points[prior_index][0] <= cost:
            prior_score = max(prior_score, prior_points[prior_index][1])
            prior_index += 1
        backbone, backbone_d, backbone_q = backbone_at_decimal_cost(cost)
        group_best = max(c.score for c in group)
        for candidate in group:
            row = {
                "score": candidate.score,
                "cost": str(candidate.cost),
                "cost_expression": candidate.expression,
                "family": "mixed_radical_two_component",
                "parameters": (
                    f"a={candidate.a},b={candidate.b},r={candidate.r},s={candidate.s},"
                    f"c={candidate.c},m={candidate.m}"
                ),
                "status": "heuristic_prediction",
                "a": candidate.a,
                "b": candidate.b,
                "r": candidate.r,
                "s": candidate.s,
                "c": candidate.c,
                "m": candidate.m,
                "generalized_backbone_score": backbone,
                "generalized_backbone_d": backbone_d,
                "generalized_backbone_q": backbone_q,
                "surplus_over_generalized": candidate.score - backbone,
                "source": "mixed-radical scan",
            }
            rows.append(row)
            if candidate.score == group_best and group_best > max(
                backbone, prior_score, mixed_score
            ):
                frontier.append(row)
        mixed_score = max(mixed_score, group_best)
        i = j

    all_path = args.out_prefix.with_name(args.out_prefix.name + "_all.csv")
    frontier_path = args.out_prefix.with_name(args.out_prefix.name + "_frontier.csv")
    for path, selected in ((all_path, rows), (frontier_path, frontier)):
        with _ws.output_path(path).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(selected)
    print(f"retained {len(rows)} classical-beating mixed-radical constructions")
    print(f"new events beyond generalized + recorded parametric families: {len(frontier)}")
    for row in frontier:
        print(
            f"M={row['score']:5d} cost={Decimal(str(row['cost'])):.12f} "
            f"{row['cost_expression']} surplus_generalized={row['surplus_over_generalized']}"
        )


if __name__ == "__main__":
    main()
