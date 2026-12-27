#!/usr/bin/env python3
"""Generic exact rank-one stability certificate for a left-step witness."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import itertools
import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")
EDGES = [(i, j) for i in range(5) for j in range(i + 1, 5)]
INDEX = {edge: k for k, edge in enumerate(EDGES)}
PERMS = list(itertools.permutations(range(5)))


def canonical(values: tuple[int, ...]) -> tuple[int, ...]:
    return min(tuple(values[INDEX[tuple(sorted((p[i], p[j])))]] for i, j in EDGES) for p in PERMS)


def cross_relations(values: tuple[int, ...]) -> bool:
    for a, b, c, d in itertools.combinations(range(5), 4):
        z = (
            values[INDEX[(a, b)]] * values[INDEX[(c, d)]],
            values[INDEX[(a, c)]] * values[INDEX[(b, d)]],
            values[INDEX[(a, d)]] * values[INDEX[(b, c)]],
        )
        if z[0] != z[1] or z[0] != z[2]:
            return False
    return True


def product_integer_range(
    lower_mean_sq: Fraction, upper_mean_sq: Fraction, radius_sq: Fraction
) -> tuple[int, int, dict]:
    # Largest integer lo with (sqrt(lower_mean_sq)-sqrt(radius_sq))^2 > lo.
    lo = int(float((lower_mean_sq ** Fraction(1, 1)))) - 10
    while True:
        rhs = lower_mean_sq + radius_sq - lo
        if rhs > 0 and rhs * rhs > 4 * lower_mean_sq * radius_sq:
            if lo + 1 >= lower_mean_sq + radius_sq:
                break
            rhs_next = lower_mean_sq + radius_sq - (lo + 1)
            if not (rhs_next > 0 and rhs_next * rhs_next > 4 * lower_mean_sq * radius_sq):
                break
            lo += 1
        else:
            lo -= 1
    # Smallest integer hi with (sqrt(upper_mean_sq)+sqrt(radius_sq))^2 < hi.
    hi = lo + 1
    while True:
        rhs = hi - upper_mean_sq - radius_sq
        if rhs > 0 and rhs * rhs > 4 * upper_mean_sq * radius_sq:
            break
        hi += 1
    return (
        lo,
        hi,
        {
            "lower_rhs_square_gap": str(
                (lower_mean_sq + radius_sq - lo) ** 2 - 4 * lower_mean_sq * radius_sq
            ),
            "upper_rhs_square_gap": str(
                (hi - upper_mean_sq - radius_sq) ** 2 - 4 * upper_mean_sq * radius_sq
            ),
        },
    )


def four_plus_one_cost_square(weights: tuple[int, ...]) -> Fraction | None:
    matrix = [[0] * 5 for _ in range(5)]
    for value, (i, j) in zip(weights, EDGES):
        matrix[i][j] = matrix[j][i] = value
    for tail in range(5):
        core = [i for i in range(5) if i != tail]
        tail_values = {matrix[tail][i] for i in core}
        core_values = {matrix[core[i]][core[j]] for i in range(4) for j in range(i + 1, 4)}
        if len(tail_values) == len(core_values) == 1:
            c = next(iter(tail_values))
            a = next(iter(core_values))
            if a > 0 and 4 * a >= c:
                return Fraction((4 * a + c) ** 2, a)
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", type=int, required=True)
    parser.add_argument("--denominator", type=int, required=True)
    parser.add_argument("--numerators", type=int, nargs=5, required=True)
    args = parser.parse_args()
    left = args.left
    right = left + 1
    D = args.denominator
    q = tuple(args.numerators)
    score = integer_floor_pair_score(q, D)
    assert score >= left
    U = Fraction(sum(q) ** 2, D)
    continuous_lower = Fraction(5 * right, 2)
    E = Fraction(2, 5) * U - right
    assert 0 <= E < 1
    variance_bound = 2 * E
    radius_sq = Fraction(4, 5) * variance_bound
    lo, hi, endpoint_checks = product_integer_range(continuous_lower / 25, U / 25, radius_sq)
    alphabet = range(lo, hi)
    assert len(alphabet) ** 10 <= 20_000_000
    cross_error = (hi - 1) * E + E * E
    assert cross_error < 1
    labeled = []
    for values in itertools.product(alphabet, repeat=10):
        if sum(values) == right and cross_relations(values):
            labeled.append(values)
    orbits = sorted({canonical(values) for values in labeled})
    costs = [four_plus_one_cost_square(weights) for weights in orbits]
    assert all(cost is not None and cost > U for cost in costs)
    output = {
        "left_M": left,
        "right_M": right,
        "witness_D": D,
        "witness_numerators": list(q),
        "witness_actual_score": score,
        "witness_cost_square_U": str(U),
        "continuous_right_lower_square": str(continuous_lower),
        "epsilon_sum_bound": str(E),
        "variance_bound": str(variance_bound),
        "coordinate_radius_square_bound": str(radius_sq),
        "edge_integer_range": [lo, hi - 1],
        "endpoint_exact_checks": endpoint_checks,
        "cross_error_bound": str(cross_error),
        "cartesian_assignments_checked": len(alphabet) ** 10,
        "labeled_rank_one_solutions": len(labeled),
        "S5_orbits": len(orbits),
        "canonical_orbits": [list(weights) for weights in orbits],
        "exact_fixed_graph_cost_squares": [str(cost) for cost in costs],
        "strict_gaps": [str(cost - U) for cost in costs],
        "conclusion": f"g5({left})^2 <= U < g5({right})^2",
        "status": "exact automatic rank-one stability certificate",
    }
    path = HERE / f"fixed_n5_m{left}_rank_one_auto_certificate.json"
    write_json_report(path, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
