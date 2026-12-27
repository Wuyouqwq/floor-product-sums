"""Vectorized exact cut closure for fixed n=9 budgets k=31 and k=32."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates.fixed_n9_integer_budget_core import three_block_partitions

import itertools
import json
from pathlib import Path

import numpy as np

N = 9
EDGES = tuple((i, j) for i in range(N) for j in range(i + 1, N))


def shifted_matrices(low: int, high: int, total: int) -> np.ndarray:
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
    return np.asarray(output, dtype=np.int64)


PARTITIONS = three_block_partitions()
FOUR_CUT_MATRIX = np.asarray(
    [
        [int((i in subset) != (j in subset)) for i, j in EDGES]
        for chosen in itertools.combinations(range(N), 4)
        for subset in [frozenset(chosen)]
    ],
    dtype=np.int64,
)
THREE_BLOCK_MATRICES = tuple(
    np.asarray(
        [
            [int(tuple(sorted((labels[i], labels[j]))) == pair) for i, j in EDGES]
            for labels in PARTITIONS
        ],
        dtype=np.int64,
    )
    for pair in ((0, 1), (0, 2), (1, 2))
)


def certify_case(
    *, budget: int, target: int, low: int, high: int, expected_count: int, expected_residual: int
) -> dict[str, object]:
    # Exact pair-cell checks, as in the first two n=9 certificates.
    lower_gap = budget * budget + 7 - 9 * (9 * (low - 1) + 1)
    assert lower_gap > 0 and lower_gap**2 > 7 * (2 * budget) ** 2
    upper_gap = 81 * (high + 1) - (budget * budget + 7)
    assert upper_gap > 0 and upper_gap**2 > 7 * (2 * budget) ** 2

    matrices = shifted_matrices(low, high, target)
    assert matrices.shape == (expected_count, 36)
    maximum_cuts = (matrices @ FOUR_CUT_MATRIX.T).max(axis=1)
    residual_indices = np.flatnonzero(4 * maximum_cuts <= budget * budget)
    assert residual_indices.size == expected_residual
    residual = matrices[residual_indices]

    p = residual @ THREE_BLOCK_MATRICES[0].T
    q = residual @ THREE_BLOCK_MATRICES[1].T
    r = residual @ THREE_BLOCK_MATRICES[2].T
    pq, pr, qr = p * q, p * r, q * r
    valid = (p > 0) & (q > 0) & (r > 0) & (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
    numerator = pq + pr + qr
    delta = numerator * numerator - budget * budget * p * q * r
    success = valid & (delta > 0)
    assert np.all(success.any(axis=1))
    chosen = success.argmax(axis=1)

    witnesses: list[dict[str, object]] = []
    minimum_delta: int | None = None
    for row, partition_index in enumerate(chosen.tolist()):
        triple = (
            int(p[row, partition_index]),
            int(q[row, partition_index]),
            int(r[row, partition_index]),
        )
        exact_delta = int(delta[row, partition_index])
        assert exact_delta > 0
        minimum_delta = exact_delta if minimum_delta is None else min(minimum_delta, exact_delta)
        witnesses.append(
            {
                "matrix_index": int(residual_indices[row]),
                "maximum_4x5_cut_weight": int(maximum_cuts[residual_indices[row]]),
                "block_labels": list(PARTITIONS[partition_index]),
                "quotient_edge_weights": list(triple),
                "integer_square_delta": exact_delta,
            }
        )

    unique_cut, cut_counts = np.unique(maximum_cuts, return_counts=True)
    return {
        "budget": budget,
        "hypothetical_improved_score": target,
        "allowed_floor_weights": list(range(low, high + 1)),
        "shifted_matrix_count": int(matrices.shape[0]),
        "closed_by_4x5_cut": int(matrices.shape[0] - residual_indices.size),
        "closed_by_three_block_quotient": int(residual_indices.size),
        "maximum_cut_histogram": {
            str(int(key)): int(value) for key, value in zip(unique_cut, cut_counts)
        },
        "minimum_selected_integer_square_delta": minimum_delta,
        "three_block_witnesses": witnesses,
    }


def main() -> None:
    case31 = certify_case(
        budget=31,
        target=427,
        low=10,
        high=13,
        expected_count=23439,
        expected_residual=1020,
    )
    case32 = certify_case(
        budget=32,
        target=455,
        low=11,
        high=14,
        expected_count=34812,
        expected_residual=4001,
    )
    result = {
        "theorem": {"F(9,31)": 426, "F(9,32)": 454},
        "balanced_witnesses": {"k=31": "(4^4,3^5)", "k=32": "(4^5,3^4)"},
        "cases": [case31, case32],
        "arithmetic": "all matrix, cut, triangle-KKT and square comparisons are int64 exact",
        "status": "PASS",
    }
    output = _ws.data_dir("verify") / "fixed_n9_third_unresolved_integer_budgets.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "theorem": result["theorem"],
                "case31": [
                    case31["shifted_matrix_count"],
                    case31["closed_by_4x5_cut"],
                    case31["closed_by_three_block_quotient"],
                    case31["minimum_selected_integer_square_delta"],
                ],
                "case32": [
                    case32["shifted_matrix_count"],
                    case32["closed_by_4x5_cut"],
                    case32["closed_by_three_block_quotient"],
                    case32["minimum_selected_integer_square_delta"],
                ],
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
