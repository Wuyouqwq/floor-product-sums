"""Exact audit for the top gap in the A6 two-square-class cost slice.

For an integer s >= 0, consider all vectors of the form

    (q_i / sqrt(5))_i  union  (p_j / sqrt(2))_j,

where sum(q_i)=30 and sum(p_j)=2s.  The canonical A6 vector is
(sqrt(5))^6 union (sqrt(2))^s.  This script checks the only finite facts
needed by the analytic argument in A6_FIXED_COST_GAP.md:

* there are 5604 partitions of 30;
* F(P)=sum_i floor(2 q_i/sqrt(10)) is at most 18;
* the within-sqrt(5) score A(P) is at most 76;
* among the 98 partitions with F(P)=18, A(P) is at most 75,
  uniquely at (5^6), and the next value is 73;
* for the canonical P, the additive replacement weight h(r) is at most
  -8 for every non-2 part r (the infinite tail is handled analytically).

All arithmetic involving sqrt(10) uses integer square comparisons.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import json
import math
from pathlib import Path


def partitions(total: int, maximum: int | None = None):
    if total == 0:
        yield ()
        return
    if maximum is None or maximum > total:
        maximum = total
    for first in range(maximum, 0, -1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


def floor_over_sqrt10(numerator: int) -> int:
    value = math.isqrt(numerator * numerator // 10)
    while 10 * (value + 1) ** 2 <= numerator * numerator:
        value += 1
    while 10 * value**2 > numerator * numerator:
        value -= 1
    return value


def within_five(parts: tuple[int, ...]) -> int:
    return sum(
        parts[i] * parts[j] // 5 for i in range(len(parts)) for j in range(i + 1, len(parts))
    )


def cross_with_two(parts: tuple[int, ...]) -> int:
    return sum(floor_over_sqrt10(2 * part) for part in parts)


def canonical_h(r: int) -> int:
    # P=(5^6), F(P)=18; h=4 W_P(r)+2r(1-F)-r^2.
    f = 6 * floor_over_sqrt10(5 * r)
    return 4 * f - 34 * r - r * r


def main() -> None:
    rows = []
    for parts in partitions(30):
        rows.append((parts, within_five(parts), cross_with_two(parts)))

    score_hist = Counter(score for _, score, _ in rows)
    max_score = max(score_hist)
    maximizers = [parts for parts, score, _ in rows if score == max_score]
    max_f = max(f_value for _, _, f_value in rows)
    f18_count = sum(f_value == 18 for _, _, f_value in rows)
    f18_rows = [(parts, score) for parts, score, f_value in rows if f_value == 18]
    f18_max_score = max(score for _, score in f18_rows)
    f18_maximizers = [parts for parts, score in f18_rows if score == f18_max_score]
    f18_next_score = max(score for _, score in f18_rows if score < f18_max_score)

    # r>=8 follows from h(r) <= r(12sqrt(10)-34-r) < -32.
    canonical_small_h = {str(r): canonical_h(r) for r in range(1, 8) if r != 2}

    result = {
        "partition_count": len(rows),
        "max_cross_with_two": max_f,
        "partitions_with_cross_18": f18_count,
        "max_within_five_score": max_score,
        "maximizers": [list(parts) for parts in maximizers],
        "f18_max_within_five_score": f18_max_score,
        "f18_maximizers": [list(parts) for parts in f18_maximizers],
        "f18_score_74_count": sum(score == 74 for _, score in f18_rows),
        "f18_second_highest_within_five_score": f18_next_score,
        "canonical_h_for_non2_r_1_to_7": canonical_small_h,
        "canonical_small_h_max": max(canonical_small_h.values()),
        "checks": {
            "partition_count_5604": len(rows) == 5604,
            "cross_at_most_18": max_f == 18,
            "global_within_score_at_most_76": max_score == 76,
            "f18_unique_score_75_is_5_power_6": f18_maximizers == [(5, 5, 5, 5, 5, 5)],
            "f18_score_74_absent": all(score != 74 for _, score in f18_rows),
            "f18_next_score_is_73": f18_next_score == 73,
            "canonical_non2_h_at_most_minus8_for_r_lt8": max(canonical_small_h.values()) <= -8,
        },
    }
    result["all_checks_pass"] = all(result["checks"].values())

    out = Path("results/a6_fixed_cost_gap_audit.json")
    _ws.output_path(out).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
