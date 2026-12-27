#!/usr/bin/env python3
"""Targeted, exact certificate for the A6 fixed-cost slice at s=2075.

This deliberately does not enumerate partitions of 4150.  It independently
recomputes the finite left-side data (all 5604 partitions of 30) and then
specializes the analytic remainder bounds to s=2075.  The result is a compact
machine-readable certificate that the top score minus one is absent throughout
the complete two-integer-grid model.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from pathlib import Path

from math_ai.certificates.mixed_hole_full_integer_proof import (
    floor_over_sqrt10,
    left_within,
    partitions_desc,
)

S = 2075


def main() -> None:
    rows: list[tuple[tuple[int, ...], int, int]] = []
    for left in partitions_desc(30):
        A = left_within(left)
        F = sum(floor_over_sqrt10(2 * q) for q in left)
        rows.append((left, A, F))

    f18 = [(left, A) for left, A, F in rows if F == 18]
    baseline = (5, 5, 5, 5, 5, 5)
    second_left = (8, 5, 5, 5, 5, 2)
    S0 = S * S + 17 * S + 75

    # Finite facts used by the remainder argument.
    assert len(rows) == 5604
    assert max(F for _, _, F in rows) == 18
    assert max(A for _, A, _ in rows) == 76
    assert len(f18) == 98
    assert [(left, A) for left, A in f18 if A == 75] == [(baseline, 75)]
    assert not any(A == 74 for _, A in f18)
    assert max(A for _, A in f18 if A < 75) == 73

    # For the baseline P=5^6, every non-2 residual block has a strictly
    # negative h-value.  Small values are checked exactly; r>=8 follows from
    # the continuous estimate in A6_FIXED_COST_GAP.md.
    baseline_h = {
        r: 4 * sum(floor_over_sqrt10(5 * r) for _ in range(6)) - 34 * r - r * r
        for r in (1, 3, 4, 5, 6, 7)
    }
    assert baseline_h == {1: -11, 3: -15, 4: -8, 5: -27, 6: -24, 7: -23}

    second_A = left_within(second_left)
    second_F = sum(floor_over_sqrt10(2 * q) for q in second_left)
    assert (second_A, second_F) == (73, 18)
    second_score = second_A + S * (S - 1) + S * second_F
    assert second_score == S0 - 2

    # If F<=17 and t=s-k is the number of surviving 2-blocks, the proof gives
    # Delta<=1-t for t>=3 and Delta<=(5-s-t)/2 for t<=2.  Since Delta is an
    # integer, record the strongest integer upper bounds at the branch edges.
    many_twos_bound = 1 - 3
    few_twos_bounds = {t: (5 - S - t) // 2 for t in range(3)}
    assert many_twos_bound == -2
    assert max(few_twos_bounds.values()) <= -2

    payload = {
        "model": {
            "left": "positive integer partitions P of 30 on 1/sqrt(5)",
            "right": "positive integer partitions R of 4150 on 1/sqrt(2)",
            "fixed_cost": "6*sqrt(5)+2075*sqrt(2)",
            "scope_warning": "complete for this two-integer-grid slice, not for arbitrary real coordinates",
        },
        "parameter_s": S,
        "top_score": S0,
        "missing_score": S0 - 1,
        "second_score": S0 - 2,
        "finite_left_certificate": {
            "partition_count": len(rows),
            "max_A_all": max(A for _, A, _ in rows),
            "max_F_all": max(F for _, _, F in rows),
            "F18_count": len(f18),
            "F18_unique_A75": list(baseline),
            "F18_A74_count": sum(A == 74 for _, A in f18),
            "F18_second_A": max(A for _, A in f18 if A < 75),
        },
        "baseline_residual_h": {str(k): v for k, v in baseline_h.items()},
        "case_bounds_on_score_difference": {
            "F18_nonbaseline": -2,
            "F18_baseline_with_nonempty_residual": -2,
            "F_at_most_17_and_t_at_least_3": many_twos_bound,
            "F_at_most_17_and_t_at_most_2": {str(k): v for k, v in few_twos_bounds.items()},
        },
        "explicit_second_place_witness": {
            "left_partition": list(second_left),
            "right_partition_compressed": {"part": 2, "multiplicity": S},
            "score": second_score,
        },
        "conclusion": {
            "unique_maximum": True,
            "top_minus_one_reachable": False,
            "top_minus_two_reachable": True,
        },
    }
    output = Path("verify") / "a6_s2075_targeted_audit.json"
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "s": S,
                "top_score": S0,
                "missing_score": S0 - 1,
                "second_score": S0 - 2,
                "left_partitions": len(rows),
                "verified": True,
                "output": str(output),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
