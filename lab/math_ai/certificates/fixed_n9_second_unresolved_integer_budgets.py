"""Exact cut certificates for fixed n=9 integer budgets k=22 and k=23.

After the same near-equality reduction used for k=13,14, the hypothetical
one-point improvements have only 902 and 258 shifted floor matrices.  Almost
all are excluded by a 4|5 cut.  The remaining 20 and 21 matrices are excluded
by a three-block quotient graph whose exact minimum has rational square.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates.fixed_n9_integer_budget_core import three_block_partitions

from fractions import Fraction
import itertools
import json
from pathlib import Path

N = 9
EDGES = tuple((i, j) for i in range(N) for j in range(i + 1, N))
FOUR_CUTS = tuple(itertools.combinations(range(N), 4))


def shifted_matrices(low: int, high: int, total: int) -> list[tuple[int, ...]]:
    values: dict[tuple[int, int], int] = {}
    output: list[tuple[int, ...]] = []

    def visit(index: int, remaining: int) -> None:
        if index == len(EDGES):
            if remaining == 0:
                output.append(tuple(values[edge] for edge in EDGES))
            return
        left = len(EDGES) - index
        if remaining < low * left or remaining > high * left:
            return
        i, j = EDGES[index]
        upper = high
        if j > i + 1:
            upper = min(upper, values[(i, j - 1)])
        if i > 0:
            upper = min(upper, values[(i - 1, j)])
        lower_value = max(low, remaining - high * (left - 1))
        upper_value = min(upper, remaining - low * (left - 1))
        for value in range(upper_value, lower_value - 1, -1):
            values[(i, j)] = value
            visit(index + 1, remaining - value)
        values.pop((i, j), None)

    visit(0, total)
    return output


THREE_PARTITIONS = three_block_partitions()


def cross_weight(matrix: tuple[int, ...], subset: frozenset[int]) -> int:
    return sum(weight for (i, j), weight in zip(EDGES, matrix) if (i in subset) != (j in subset))


def quotient_weights(matrix: tuple[int, ...], labels: tuple[int, ...]) -> tuple[int, int, int]:
    weights = [0, 0, 0]
    pair_index = {(0, 1): 0, (0, 2): 1, (1, 2): 2}
    for (i, j), weight in zip(EDGES, matrix):
        a, b = labels[i], labels[j]
        if a != b:
            weights[pair_index[tuple(sorted((a, b)))]] += weight
    return tuple(weights)  # type: ignore[return-value]


def triangle_cost_square(weights: tuple[int, int, int]) -> Fraction | None:
    """Exact all-tight three-vertex optimum, if its KKT multipliers are nonnegative."""

    p, q, r = weights
    if min(weights) <= 0:
        return None
    # With D=sqrt(p*q*r), the three coordinates are pq/D, pr/D, qr/D.
    # Nonnegative KKT multipliers are exactly the three integer triangle tests.
    pq = p * q
    if pq + p * r < q * r:
        return None
    if pq + q * r < p * r:
        return None
    if p * r + q * r < pq:
        return None
    numerator = pq + p * r + q * r
    return Fraction(numerator * numerator, p * q * r)


def best_three_block_certificate(matrix: tuple[int, ...], budget: int) -> dict[str, object]:
    best_square = Fraction(0)
    best_labels: tuple[int, ...] | None = None
    best_weights: tuple[int, int, int] | None = None
    for labels in THREE_PARTITIONS:
        weights = quotient_weights(matrix, labels)
        square = triangle_cost_square(weights)
        if square is not None and square > best_square:
            best_square = square
            best_labels = labels
            best_weights = weights
    assert best_labels is not None and best_weights is not None
    assert best_square > budget * budget
    return {
        "block_labels": list(best_labels),
        "quotient_edge_weights": list(best_weights),
        "quotient_minimum_cost_square": f"{best_square.numerator}/{best_square.denominator}",
        "strict_square_margin": (
            f"{(best_square-budget*budget).numerator}/" f"{(best_square-budget*budget).denominator}"
        ),
    }


def certify_case(
    *, budget: int, score: int, low: int, high: int, expected_matrices: int, expected_residual: int
) -> dict[str, object]:
    # The pair-product interval is ((k-sqrt(7))/9)^2 ..
    # ((k+sqrt(7))/9)^2.  The lower endpoint must lie more than 1/9
    # above low-1, while the upper endpoint lies below high+1.
    lower_rational_part = budget * budget + 7 - 9 * (9 * (low - 1) + 1)
    lower_radical_coefficient = 2 * budget
    assert lower_rational_part > 0
    assert lower_rational_part**2 > 7 * lower_radical_coefficient**2
    upper_rational_gap = 81 * (high + 1) - (budget * budget + 7)
    assert upper_rational_gap > 0
    assert upper_rational_gap**2 > 7 * (2 * budget) ** 2

    matrices = shifted_matrices(low, high, score)
    assert len(matrices) == expected_matrices
    cut_closed = 0
    residual_rows: list[dict[str, object]] = []
    maximum_cut_histogram: dict[int, int] = {}
    for index, matrix in enumerate(matrices):
        maximum_cut = max(cross_weight(matrix, frozenset(subset)) for subset in FOUR_CUTS)
        maximum_cut_histogram[maximum_cut] = maximum_cut_histogram.get(maximum_cut, 0) + 1
        if 4 * maximum_cut > budget * budget:
            cut_closed += 1
            continue
        row = best_three_block_certificate(matrix, budget)
        row.update({"matrix_index": index, "maximum_4x5_cut_weight": maximum_cut})
        residual_rows.append(row)
    assert len(residual_rows) == expected_residual
    assert cut_closed + len(residual_rows) == len(matrices)
    return {
        "budget": budget,
        "hypothetical_improved_score": score,
        "allowed_floor_weights": [low, high] if high == low + 1 else list(range(low, high + 1)),
        "pair_cell_integer_checks": {
            "lower_endpoint_more_than_1/9_above_previous_integer": (
                f"{lower_rational_part}^2 > 7*{lower_radical_coefficient}^2"
            ),
            "upper_endpoint_below_next_integer": f"{upper_rational_gap}^2 > 7*{2*budget}^2",
        },
        "shifted_matrix_count": len(matrices),
        "closed_by_4x5_cut": cut_closed,
        "closed_by_three_block_quotient": len(residual_rows),
        "maximum_4x5_cut_histogram": {
            str(key): maximum_cut_histogram[key] for key in sorted(maximum_cut_histogram)
        },
        "three_block_certificates": residual_rows,
    }


def main() -> None:
    case22 = certify_case(
        budget=22,
        score=215,
        low=5,
        high=7,
        expected_matrices=902,
        expected_residual=20,
    )
    case23 = certify_case(
        budget=23,
        score=235,
        low=6,
        high=8,
        expected_matrices=258,
        expected_residual=21,
    )
    result = {
        "theorem": {"F(9,22)": 214, "F(9,23)": 234},
        "balanced_witnesses": {
            "k=22": "(3^4,2^5)",
            "k=23": "(3^5,2^4)",
        },
        "near_equality_identity": "V/2+E=1/9",
        "certificate_principle": {
            "two_block": "AB>=W and A+B=T imply T^2>=4W",
            "three_block": "AB>=p, AC>=q, BC>=r; all-tight KKT cost^2=(pq+pr+qr)^2/(pqr)",
        },
        "cases": [case22, case23],
        "arithmetic": "integer enumeration and Fraction comparisons only",
        "status": "PASS",
    }
    output = _ws.data_dir("verify") / "fixed_n9_second_unresolved_integer_budgets.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "theorem": result["theorem"],
                "case22": [
                    case22["shifted_matrix_count"],
                    case22["closed_by_4x5_cut"],
                    case22["closed_by_three_block_quotient"],
                ],
                "case23": [
                    case23["shifted_matrix_count"],
                    case23["closed_by_4x5_cut"],
                    case23["closed_by_three_block_quotient"],
                ],
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
