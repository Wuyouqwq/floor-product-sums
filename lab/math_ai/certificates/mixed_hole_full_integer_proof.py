#!/usr/bin/env python3
"""Finite certificate excluding score 58324 in the full two-class integer grid.

The fixed cost is

    sum(P)/sqrt(5) + sum(R)/sqrt(2),  sum(P)=30, sum(R)=466.

All 5604 partitions P of 30 are enumerated.  An exact potential identity and
per-part upper bounds then cover *every* partition R of 466 without listing
the astronomically many R partitions.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from collections import Counter
from fractions import Fraction

from math_ai.certificates._mixed_exact import floor_over_sqrt10, pairwise_floor_sum, partitions_desc

TARGET = 58324
RIGHT_SUM = 466
RIGHT_BASE_COUNT = 233
RIGHT_BASE_WITHIN = 2 * RIGHT_BASE_COUNT * (RIGHT_BASE_COUNT - 1) // 2


def left_within(parts: tuple[int, ...]) -> int:
    return pairwise_floor_sum(parts, 5)


def encoded(parts: tuple[int, ...]) -> list[list[int]]:
    return [[part, count] for part, count in sorted(Counter(parts).items(), reverse=True)]


def frac_json(value: Fraction) -> dict[str, int]:
    return {"numerator": value.numerator, "denominator": value.denominator}


def main() -> None:
    floor_table = [[0] * (RIGHT_SUM + 1) for _ in range(31)]
    for q in range(1, 31):
        for r in range(1, RIGHT_SUM + 1):
            floor_table[q][r] = floor_over_sqrt10(q * r)

    total_left = 0
    f_distribution: Counter[int] = Counter()
    f18_a_distribution: Counter[int] = Counter()
    f18_records: list[dict[str, object]] = []
    f_less_worst: dict[str, object] | None = None
    f_less_worst_bound: Fraction | None = None
    global_f18_odd_max = -(10**9)
    global_f18_even_non2_max = -(10**9)
    original_record: dict[str, object] | None = None

    for parts in partitions_desc(30):
        total_left += 1
        A = left_within(parts)
        f = [0] * (RIGHT_SUM + 1)
        for q in parts:
            row = floor_table[q]
            for r in range(1, RIGHT_SUM + 1):
                f[r] += row[r]
        F = f[2]
        f_distribution[F] += 1
        h = [0] + [4 * f[r] + 2 * r * (1 - F) - r * r for r in range(1, RIGHT_SUM + 1)]
        base_score = A + RIGHT_BASE_WITHIN + RIGHT_BASE_COUNT * F

        if F < 18:
            max_ratio, maximizing_r = max((Fraction(h[r], r), r) for r in range(1, RIGHT_SUM + 1))
            # For any R with sum 466, sum h(r_i) <= 466*max(h(r)/r),
            # and subtracting odd_count*(odd_count-1) can only lower it.
            upper = Fraction(base_score) + Fraction(RIGHT_SUM, 4) * max_ratio
            if f_less_worst_bound is None or upper > f_less_worst_bound:
                f_less_worst_bound = upper
                f_less_worst = {
                    "left_counts": encoded(parts),
                    "left_within_A": A,
                    "F_cross_at_2": F,
                    "max_h_over_r": frac_json(max_ratio),
                    "maximizing_r": maximizing_r,
                    "score_upper_bound": frac_json(upper),
                    "integer_score_upper_bound": upper.numerator // upper.denominator,
                }
            continue

        if F > 18:
            raise AssertionError(f"unexpected F>18 for {parts}")
        f18_a_distribution[A] += 1
        odd_max, odd_arg = max((h[r], r) for r in range(1, RIGHT_SUM + 1, 2))
        even_max, even_arg = max((h[r], r) for r in range(2, RIGHT_SUM + 1, 2) if r != 2)
        global_f18_odd_max = max(global_f18_odd_max, odd_max)
        global_f18_even_non2_max = max(global_f18_even_non2_max, even_max)
        record = {
            "left_counts": encoded(parts),
            "left_within_A": A,
            "F_cross_at_2": F,
            "base_score_with_right_all_twos": base_score,
            "max_h_on_odd_r": odd_max,
            "odd_argmax_r": odd_arg,
            "max_h_on_even_r_except_2": even_max,
            "even_argmax_r": even_arg,
        }
        f18_records.append(record)
        if parts == (5,) * 6:
            original_record = record

    assert total_left == 5604
    assert max(f_distribution) == 18
    assert f_distribution[18] == 98
    assert f_less_worst_bound is not None and f_less_worst_bound < TARGET
    assert f_less_worst is not None and f_less_worst["integer_score_upper_bound"] == 58208
    assert global_f18_odd_max == 1
    assert global_f18_even_non2_max == -4
    assert f18_a_distribution[74] == 0
    assert f18_a_distribution[75] == 1
    assert original_record is not None
    assert original_record["left_counts"] == [[5, 6]]
    assert original_record["max_h_on_odd_r"] == -11
    assert original_record["max_h_on_even_r_except_2"] == -8

    # Proof split:
    # * F<18: the recorded rational bound is <=58208.
    # * F=18: h(2)=0, h(even!=2)<=-4, h(odd)<=1. Since sum R is
    #   even, the odd part count o is even, and H=sum h-o(o-1)<=0.
    #   No left type has A=74; A<=73 gives score<=58323.
    # * The unique A=75 type is 5^6. For it, any non-2 even part costs
    #   at least 8 in H; if only odd non-2 parts occur, there are at least
    #   two and H<=-24. Thus H is 0 for R=2^233 and <=-8 otherwise.
    #   Its possible top score is 58325 or <=58323, never 58324.
    payload = {
        "metadata": {
            "cost": "30/sqrt(5)+466/sqrt(2)=6*sqrt(5)+233*sqrt(2)",
            "target_score": TARGET,
            "grid": "P_i/sqrt(5), R_j/sqrt(2) with positive integer P_i,R_j",
            "result": "score 58324 is impossible in the full fixed-cost two-square-class integer grid",
            "scope_warning": "does not cover fractional refinements, additional algebraic classes, or arbitrary real coordinates",
        },
        "identity": {
            "definitions": (
                "A=Phi_5(P), f_P(r)=sum_q floor(q*r/sqrt(10)), F=f_P(2), "
                "h_P(r)=4*f_P(r)+2*r*(1-F)-r^2, o=#odd parts of R"
            ),
            "score_formula": ("score(P,R)=A+54056+233F+(sum_{r in R} h_P(r)-o(o-1))/4"),
            "derivation_scope": "exact for every positive integer partition P of 30 and R of 466",
        },
        "finite_checks": {
            "left_partition_count": total_left,
            "F_distribution": {str(k): v for k, v in sorted(f_distribution.items())},
            "F18_left_partition_count": len(f18_records),
            "F18_A_distribution": {str(k): v for k, v in sorted(f18_a_distribution.items())},
            "F_less_18_worst_bound": f_less_worst,
            "F18_global_max_h_odd": global_f18_odd_max,
            "F18_global_max_h_even_except_2": global_f18_even_non2_max,
            "F18_A74_count": f18_a_distribution[74],
            "F18_A75_count": f18_a_distribution[75],
            "unique_A75_record": original_record,
        },
        "proof_cases": [
            {
                "case": "F<18",
                "conclusion": "every integer R has score <=58208",
                "reason": "sum h(r_i) <=466*max_r h(r)/r and -o(o-1)<=0; exhaustive exact rational check over all such P",
            },
            {
                "case": "F=18 and A<=73",
                "conclusion": "every integer R has score <=58323",
                "reason": "even total forces even o; h(odd)<=1, h(even!=2)<=-4, h(2)=0 imply H<=0",
            },
            {
                "case": "F=18 and A=74",
                "conclusion": "empty case",
                "reason": "none of the 98 exact left partitions has A=74",
            },
            {
                "case": "unique F=18,A=75 left type P=5^6",
                "conclusion": "R=2^233 scores 58325; every other R scores <=58323",
                "reason": "for this P, h(odd)<=-11 and h(even!=2)<=-8",
            },
        ],
        "full_integer_grid_exact_58324_count": 0,
        "full_integer_grid_top_spectrum": {"maximum": 58325, "next_upper_bound": 58323},
    }
    _ws.output_path("verify/mixed_hole_full_integer_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# M=58324：固定两平方类整数网格中的完整不存在证明",
        "",
        "结论：在所有 `P_i/sqrt(5), R_j/sqrt(2)`、`P_i,R_j` 为正整数且 `sum P=30, sum R=466` 的构造中，得分 **58324 不可能出现**。最高分为 58325；除该唯一顶型外，其余构造至多 58323。",
        "",
        "令 `A=Phi_5(P)`、`f_P(r)=sum_q floor(qr/sqrt(10))`、`F=f_P(2)`、`h_P(r)=4f_P(r)+2r(1-F)-r^2`，并令 `o` 为 R 中奇数部件数。精确恒等式为",
        "",
        "`score(P,R)=A+54056+233F + (sum h_P(r)-o(o-1))/4`。",
        "",
        f"- 完整枚举 P 的 5604 个分拆。F<18 的全部情形用 `sum h <= 466 max(h/r)` 严格压到 **{f_less_worst['integer_score_upper_bound']}**。",
        "- F=18 恰有 98 个 P。逐个精确检查得：奇 r 上 `h<=1`，偶 r≠2 上 `h<=-4`，且 `h(2)=0`；因为 sum R 为偶数，奇部件数 o 必为偶数，所以修正项 H 始终<=0。",
        "- 98 型中没有 A=74；A<=73 时总分至多58323。唯一 A=75 是 P=5^6。对它，奇 r 上 h<=-11、偶 r≠2 上 h<=-8，所以 R=2^233 给58325，而任意别的 R 至多58323。",
        "",
        "这已经覆盖 K=0..233 的所有整数重分拆，不再只是局部 K 窗口。它仍不是一般实域反例：细分有理网格、额外代数平方类和任意实坐标尚未排除。",
        "",
    ]
    _ws.output_path("verify/MIXED_HOLE_FULL_INTEGER_PROOF.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "left_partition_count": total_left,
                "F18_count": len(f18_records),
                "F_less_18_integer_upper": f_less_worst["integer_score_upper_bound"],
                "A74_count": f18_a_distribution[74],
                "A75_count": f18_a_distribution[75],
                "exact_58324_count": 0,
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
