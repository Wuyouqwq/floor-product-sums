"""Audit the dominant 1+4+4 quotient pattern in all proven n=9 layers."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates import (
    fixed_n9_second_unresolved_integer_budgets as SECOND,
    fixed_n9_third_unresolved_integer_budgets as THIRD,
)

from collections import Counter
import json

import numpy as np

HERE = _ws.data_dir("verify")
EDGES = tuple((i, j) for i in range(9) for j in range(i + 1, 9))


def partitions_144() -> list[tuple[int, ...]]:
    return [
        labels
        for labels in THIRD.PARTITIONS
        if tuple(sorted(Counter(labels).values())) == (1, 4, 4)
    ]


LABELS = partitions_144()
assert len(LABELS) == 315
assert len(SECOND.THREE_PARTITIONS) == len(THIRD.PARTITIONS) == 3025
CROSS = tuple(
    np.asarray(
        [
            [int(tuple(sorted((labels[i], labels[j]))) == pair) for i, j in EDGES]
            for labels in LABELS
        ],
        dtype=np.int64,
    )
    for pair in ((0, 1), (0, 2), (1, 2))
)


def certify(*, budget: int, target: int, low: int, high: int) -> dict[str, int]:
    matrices = THIRD.shifted_matrices(low, high, target)
    maximum_cuts = (matrices @ THIRD.FOUR_CUT_MATRIX.T).max(axis=1)
    residual = matrices[4 * maximum_cuts <= budget * budget]
    p, q, r = (residual @ cross.T for cross in CROSS)
    pq, pr, qr = p * q, p * r, q * r
    valid = (p > 0) & (q > 0) & (r > 0) & (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
    numerator = pq + pr + qr
    delta = numerator * numerator - budget**2 * p * q * r
    success = valid & (delta > 0)
    assert np.all(success.any(axis=1))
    selected_delta = np.where(success, delta, np.iinfo(np.int64).max).min(axis=1)
    return {
        "shifted_matrices": int(len(matrices)),
        "cut_residual": int(len(residual)),
        "closed_by_1+4+4": int(np.count_nonzero(success.any(axis=1))),
        "minimum_available_integer_delta": int(selected_delta.min()),
    }


def main() -> None:
    cases = {
        "k22": certify(budget=22, target=215, low=5, high=7),
        "k23": certify(budget=23, target=235, low=6, high=8),
        "k31": certify(budget=31, target=427, low=10, high=13),
        "k32": certify(budget=32, target=455, low=11, high=14),
    }
    atlas = json.loads(
        _ws.read_text(HERE / "fixed_n9_three_block_template_atlas.json", encoding="utf-8")
    )
    dominant = atlas["dominant_1+4+4_audit"]
    for name in ("q4_k40", "q4_k41", "q5_k49", "q5_k50"):
        assert dominant[name]["genuinely_needs_other_block_size"] == 0
    cases.update(
        {
            "k40": {
                "cut_residual": atlas["source_rows"]["q4_k40"],
                "closed_by_1+4+4": atlas["source_rows"]["q4_k40"],
            },
            "k41": {
                "cut_residual": atlas["source_rows"]["q4_k41"],
                "closed_by_1+4+4": atlas["source_rows"]["q4_k41"],
            },
            "k49": {
                "cut_residual": atlas["source_rows"]["q5_k49"],
                "closed_by_1+4+4": atlas["source_rows"]["q5_k49"],
            },
            "k50": {
                "cut_residual": atlas["source_rows"]["q5_k50"],
                "closed_by_1+4+4": atlas["source_rows"]["q5_k50"],
            },
        }
    )
    result = {
        "three_block_partitions_total": 3025,
        "one_plus_four_plus_four_partitions": len(LABELS),
        "cases": cases,
        "conclusion": (
            "Every 4|5-cut residual in the eight processed budgets "
            "22,23,31,32,40,41,49,50 is closed by a 1+4+4 quotient."
        ),
        "status": "PASS",
    }
    output = HERE / "fixed_n9_one_four_four_universal_audit.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
