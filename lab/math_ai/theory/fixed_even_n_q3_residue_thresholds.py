"""Exact finite bridges and analytic tails for the n=6,8 q=3 unit clique."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import hashlib
import json
import math

OUTPUT = _ws.data_dir("results") / "fixed_even_n_q3_residue_thresholds.json"


def ceil_sqrt(value: int) -> int:
    root = math.isqrt(value)
    return root if root * root == value else root + 1


def interval(n: int, a: int) -> tuple[int, int] | None:
    # Three balanced positive tails.  The lower endpoint makes every tail at
    # least ceil(sqrt(a)); the upper endpoints enforce both floor=1 and the
    # strict next-level certificate.
    lower = 3 * ceil_sqrt(a)
    product_upper = 3 * math.isqrt(2 * a - 1)
    certificate_upper = math.isqrt((8 * n * a - 1) // (n - 1))
    upper = min(product_upper, certificate_upper)
    if lower > upper:
        return None
    A = n // 2
    return A * a + lower, A * a + upper


def audit(n: int, analytic_a0: int) -> dict[str, object]:
    d = n - 1
    k = 3
    covered_end = 0
    last_gap_end = 0
    intervals = 0
    for a in range(1, analytic_a0 + 2):
        current = interval(n, a)
        if current is None:
            continue
        start, end = current
        intervals += 1
        if start > covered_end + 1:
            last_gap_end = start - 1
        covered_end = max(covered_end, end)

    start_interval = interval(n, analytic_a0)
    next_interval = interval(n, analytic_a0 + 1)
    assert start_interval and next_interval and next_interval[0] <= start_interval[1] + 1
    hybrid_N = last_gap_end + 1
    # Re-scan the claimed finite bridge with no gaps.
    union_end = 0
    for a in range(1, analytic_a0 + 2):
        current = interval(n, a)
        if current is None:
            continue
        start, end = current
        if end < hybrid_N:
            continue
        start = max(start, hybrid_N)
        if union_end == 0:
            assert start == hybrid_N
        else:
            assert start <= union_end + 1
        union_end = max(union_end, end)
    assert union_end >= next_interval[1]
    return {
        "n": n,
        "d_n": d,
        "residue": 3,
        "analytic_overlap_a0": analytic_a0,
        "analytic_start_interval_N": list(start_interval),
        "analytic_residue_M_cutoff": d * start_interval[0] + k,
        "finite_last_uncovered_N": last_gap_end,
        "hybrid_all_N_from": hybrid_N,
        "hybrid_residue_M_cutoff": d * hybrid_N + k,
        "intervals_tested": intervals,
    }


def main() -> None:
    rows = [audit(6, 3750), audit(8, 87248)]
    result = {
        "family": "q=3 balanced unit-clique tails",
        "rows": rows,
        "analytic_sufficient_conditions": {
            "n6": "sqrt(48a/5)-3sqrt(a+1)>=6, implied by a>=3750",
            "n8": "8sqrt(a/7)-3sqrt(a+1)>=7, implied by a>=87248",
        },
        "evidence_boundary": "Hybrid cutoff uses exact finite interval union below a0 and an analytic no-gap inequality from a0 onward.",
    }
    payload = write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    print(hashlib.sha256(payload.encode()).hexdigest())


if __name__ == "__main__":
    main()
