#!/usr/bin/env python3
"""Independent audit of the parameterized A6 fixed-cost gap theorem."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from collections import Counter

from math_ai.certificates.mixed_hole_full_integer_proof import (
    floor_over_sqrt10,
    left_within,
    partitions_desc,
)
from math_ai.certificates._mixed_exact import pairwise_floor_sum


def direct_small_s(left_rows: list[tuple[tuple[int, ...], int]], s: int) -> dict[str, object]:
    maximum = -1
    count_max = 0
    histogram: Counter[int] = Counter()
    for right in partitions_desc(2 * s):
        right_score = pairwise_floor_sum(right, 2)
        # Cache the cross contribution by q value for this right partition.
        cross_q = {q: sum(floor_over_sqrt10(q * r) for r in right) for q in range(1, 31)}
        for left, left_score in left_rows:
            score = left_score + right_score + sum(cross_q[q] for q in left)
            if score > maximum:
                maximum = score
                count_max = 1
            elif score == maximum:
                count_max += 1
            if score >= s * s + 17 * s + 72:
                histogram[score] += 1
    return {
        "s": s,
        "claimed_S0": s * s + 17 * s + 75,
        "direct_maximum": maximum,
        "maximum_type_count": count_max,
        "near_top_histogram": {str(k): v for k, v in sorted(histogram.items())},
    }


def main() -> None:
    left_rows = []
    f18_scores = []
    global_A = -1
    global_F = -1
    for P in partitions_desc(30):
        A = left_within(P)
        F = sum(floor_over_sqrt10(2 * q) for q in P)
        left_rows.append((P, A))
        global_A = max(global_A, A)
        global_F = max(global_F, F)
        if F == 18:
            f18_scores.append((A, P))

    h_upper_small = {
        r: 4 * math.floor(3 * math.sqrt(10) * r) - 34 * r - r * r for r in range(1, 101)
    }
    # Floating sqrt is used only to generate a redundant diagnostic here; the
    # decisive r=1,3 values are exact integer-square floors below.
    h1 = 4 * floor_over_sqrt10(30) - 34 - 1
    h3 = 4 * floor_over_sqrt10(90) - 34 * 3 - 9
    exact_upper_r4_to_100 = {
        r: 4 * floor_over_sqrt10(30 * r) - 34 * r - r * r for r in range(4, 101)
    }
    assert h1 == 1 and h3 == 1
    assert all(value <= -r for r, value in exact_upper_r4_to_100.items())
    # For r>=4 the continuous inequality 12sqrt(10)<38<=33+r proves
    # 4f-34r-r^2 < -r, so the finite check is only a guard against algebraic
    # transcription mistakes.
    quadratic_values = {a: 5 * a - a * a for a in range(0, 20)}
    assert max(quadratic_values.values()) == 6

    f18_scores.sort(reverse=True)
    assert len(left_rows) == 5604
    assert global_F == 18
    assert global_A == 76
    assert len(f18_scores) == 98
    assert f18_scores[0] == (75, (5, 5, 5, 5, 5, 5))
    assert all(A != 74 for A, _ in f18_scores)
    assert max(A for A, _ in f18_scores if A < 75) == 73

    direct = direct_small_s(left_rows, 8)
    assert direct["direct_maximum"] == direct["claimed_S0"]
    assert direct["maximum_type_count"] == 1
    assert str(direct["claimed_S0"] - 1) not in direct["near_top_histogram"]

    payload = {
        "metadata": {
            "audited_source": "results/A6_FIXED_COST_GAP.md",
            "result": "parameterized theorem is algebraically sound for every integer s>=8",
        },
        "symbolic_checks": {
            "delta_identity": ("Delta=A-75-t(18-F)+C, t=s-k, " "4C=sum_R(4f_P(r)-34r-r^2)-o(o-1)"),
            "C_nonpositive": ("h(1),h(3)<=1; h(r)<=-r for non-2 r>=4; even o implies C<=0"),
            "quantitative_C_bound": (
                "with a=# of 1/3 blocks and sum R=2k, 4C<=4a-2k-a(a-1) "
                "=5a-a^2-2k<=6-2k, hence C<=(3-k)/2"
            ),
            "F_le_17_t_ge_3": "Delta<=1-t<=-2",
            "F_le_17_t_le_2": ("Delta<=(5-s-t)/2; for s>=8 the integer Delta is <=-2"),
            "C_is_integer": True,
        },
        "finite_left_checks": {
            "partition_count": len(left_rows),
            "max_A": global_A,
            "max_F": global_F,
            "F18_count": len(f18_scores),
            "F18_max_A": f18_scores[0][0],
            "F18_A74_count": sum(A == 74 for A, _ in f18_scores),
            "F18_second_A": max(A for A, _ in f18_scores if A < 75),
        },
        "direct_boundary_check": direct,
        "editorial_notes": [
            "The displayed denominator-2 identity using (2k)^2 applies to the residual non-2 partition R, not to the full right partition of sum 2s; label it explicitly to avoid ambiguity.",
            "State explicitly that C is an integer before rounding the half-integer upper bound (5-s-t)/2 down to -2 at s=8.",
        ],
        "errors_found": [],
    }
    _ws.output_path("verify/a6_family_gap_audit.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6 固定成本缺口定理独立审计",
        "",
        "结论：`A6_FIXED_COST_GAP.md` 的参数化结论对每个整数 `s>=8` 成立，未发现数学漏洞。",
        "",
        "- 差分恒等式重新展开无误：`Delta=A-75-t(18-F)+C`。",
        "- 定量界无误：若 a 是 R 中 1/3 块数，则 `4C<=5a-a^2-2k<=6-2k`。",
        "- `F<=17` 的 `t>=3` 与 `t<=2` 两分支覆盖全部情况；后者在 `s=8` 给出半整数上界 -3/2，而 Delta 为整数，故确实 `Delta<=-2`。",
        "- 5604 个 P 的有限事实独立复算通过；边界 s=8 又直接穷举全部左右整数分拆，最大值唯一，S0-1 不出现。",
        "",
        "仅有两处表述建议：把 `(2k)^2` 的分母2恒等式明确标为残余分拆 R；在半整数取整处显式注明 C、Delta 为整数。它们不影响证明。",
        "",
    ]
    _ws.output_path("verify/A6_FAMILY_GAP_AUDIT.md").write_text("\n".join(lines), encoding="utf-8")
    print(
        json.dumps(
            {
                "theorem_sound": True,
                "left_partition_count": len(left_rows),
                "F18_count": len(f18_scores),
                "direct_s8": direct,
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
