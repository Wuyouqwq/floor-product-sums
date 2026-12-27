#!/usr/bin/env python3
"""Independent pure-Python exact regression for the A6 symbolic lemmas."""

from __future__ import annotations

from math_ai import workspace as _ws

import json

from math_ai.certificates.mixed_hole_full_integer_proof import partitions_desc
from math_ai.certificates._mixed_exact import floor_ratio_sqrt, pairwise_floor_sum


def cores(total: int, excluded: int) -> list[tuple[int, ...]]:
    if total == 0:
        return [()]
    return [parts for parts in partitions_desc(total) if excluded not in parts]


def run_stratum(s: int, k5: int, k2: int, K5: int, K2: int) -> dict[str, object]:
    left_standard = 5 * k5
    right_standard = 2 * k2
    left_core_count = 6 - K5
    right_core_count = s - K2
    left_cores = cores(left_standard * K5, left_standard)
    right_cores = cores(right_standard * K2, right_standard)
    denominator_left = 5 * k5 * k5
    denominator_right = 2 * k2 * k2
    denominator_cross = 10 * k5 * k5 * k2 * k2
    top = s * s + 17 * s + 75
    target = top - 1
    maximum = -(10**30)
    target_count = 0
    top_count = 0
    witness = None
    combinations = 0

    left_rows = []
    for core in left_cores:
        left_within = 5 * left_core_count * (left_core_count - 1) // 2
        left_within += sum(left_core_count * (left_standard * p // denominator_left) for p in core)
        left_within += pairwise_floor_sum(core, denominator_left)

        def feature(q: int) -> int:
            result = left_core_count * floor_ratio_sqrt(left_standard * q, denominator_cross)
            result += sum(floor_ratio_sqrt(p * q, denominator_cross) for p in core)
            return result

        left_rows.append((core, left_within, feature(right_standard), feature))

    for left_core, left_within, standard_feature, feature in left_rows:
        for right_core in right_cores:
            right_within = right_core_count * (right_core_count - 1)
            right_within += sum(
                right_core_count * (right_standard * q // denominator_right) for q in right_core
            )
            right_within += pairwise_floor_sum(right_core, denominator_right)
            score = left_within + right_within + right_core_count * standard_feature
            score += sum(feature(q) for q in right_core)
            combinations += 1
            if score > maximum:
                maximum = score
                witness = {"left_core": list(left_core), "right_core": list(right_core)}
            target_count += score == target
            top_count += score == top

    return {
        "s": s,
        "k5": k5,
        "k2": k2,
        "K5": K5,
        "K2": K2,
        "left_core_count": len(left_cores),
        "right_core_count": len(right_cores),
        "combination_count": combinations,
        "top": top,
        "target": target,
        "maximum_score": maximum,
        "maximum_deficit": top - maximum,
        "target_count": target_count,
        "top_count": top_count,
        "maximum_witness": witness,
    }


def main() -> None:
    jobs: set[tuple[int, int, int, int, int]] = set()
    for s in (233, 2075):
        # Direct left-neighbour refinements and K1.
        for k5 in (1, 2, 3):
            for K5 in (1, 2):
                jobs.add((s, k5, 1, K5, 0))
        # Direct right-neighbour refinements through scale 6.
        for k2 in range(1, 7):
            for K2 in (1, 2):
                jobs.add((s, 1, k2, 0, K2))
        # Small simultaneous cells independently of the C++ checkpoint runs.
        for k5, k2 in ((2, 2), (3, 1), (1, 3)):
            for K5 in (1, 2):
                for K2 in (1, 2):
                    jobs.add((s, k5, k2, K5, K2))

    records = [run_stratum(*job) for job in sorted(jobs)]
    assert all(int(row["target_count"]) == 0 for row in records)
    assert all(int(row["maximum_score"]) <= int(row["top"]) - 2 for row in records)
    payload = {
        "metadata": {
            "method": "independent pure-Python integer-floor enumeration; does not read C++ checkpoints",
            "coverage": "selected one-sided and simultaneous exact-K cells at s=233,2075",
            "scope_warning": "regression, not global enumeration of every scale/K",
        },
        "summary": {
            "job_count": len(records),
            "combination_count": sum(int(row["combination_count"]) for row in records),
            "target_count": sum(int(row["target_count"]) for row in records),
            "closest_nonstandard_deficit": min(int(row["maximum_deficit"]) for row in records),
            "scores_closer_than_S0_minus_2": sum(
                int(row["maximum_deficit"]) < 2 for row in records
            ),
        },
        "records": records,
    }
    _ws.output_path("verify/a6_symbolic_independent_regression.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
