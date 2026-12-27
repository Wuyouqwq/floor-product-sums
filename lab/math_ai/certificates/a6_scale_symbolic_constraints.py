#!/usr/bin/env python3
"""Scale-independent sign and residue constraints for A6 local grids."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from decimal import Decimal, localcontext

from math_ai.certificates.mixed_hole_full_integer_proof import floor_over_sqrt10, partitions_desc
from math_ai.certificates._mixed_exact import pairwise_floor_sum


def main() -> None:
    # Right-only exact-K strata.  For a fine-scale core q_i with sum 2kK,
    # write delta=sum(q_i mod k)/k.  The score difference is
    #   D=-delta*(s-K)+B+6H-K^2-17K.
    # B<=K^2-1 and H<=floor(K*sqrt(10)).
    right_rows = []
    for K in range(1, 11):
        threshold_t = 6 * math.isqrt(10 * K * K) - 17 * K
        # isqrt(10*K^2)=floor(K*sqrt(10)) exactly.
        assert math.isqrt(10 * K * K) == math.floor(K * math.sqrt(10))
        coarse_differences = []
        for core in partitions_desc(2 * K):
            if 2 in core:
                continue
            B = pairwise_floor_sum(core, 2)
            H = sum(floor_over_sqrt10(5 * q) for q in core)
            coarse_differences.append(B + 6 * H - K * K - 17 * K)
        assert -1 not in coarse_differences
        right_rows.append(
            {
                "K": K,
                "fine_residue_exclusion_condition": f"s-K>{threshold_t}",
                "equivalent_s_lower_bound": K + threshold_t + 1,
                "coarse_exact_core_count": len(coarse_differences),
                "coarse_target_minus_one_count": coarse_differences.count(-1),
                "coarse_best_difference": max(coarse_differences),
            }
        )

    # Left-only exact-K strata.  If s>=16, F<=18 and A<=89 imply that a
    # target D=-1 must have F=18,A=74.  With core p_i of sum 5kK and
    # delta=sum(p_i mod k)/k, these become
    #   H=3K,
    #   B=5*C(K,2)+(6-K)*delta-1.
    left_rows = []
    for K in range(1, 7):
        strict_continuous_bound = 5 * K * 5 * K / 10
        integer_B_upper = math.ceil(strict_continuous_bound) - 1
        possible_positive_deltas = []
        for delta in range(1, 5 * K):
            required_B = 5 * K * (K - 1) // 2 + (6 - K) * delta - 1
            if required_B <= integer_B_upper:
                possible_positive_deltas.append(delta)

        coarse_hits = []
        for core in partitions_desc(5 * K):
            if 5 in core:
                continue
            B = pairwise_floor_sum(core, 5)
            H = sum(floor_over_sqrt10(2 * p) for p in core)
            A = 5 * (6 - K) * (5 - K) // 2 + 5 * K * (6 - K) + B
            F = 3 * (6 - K) + H
            if (A, F) == (74, 18):
                coarse_hits.append(list(core))
        assert not coarse_hits
        left_rows.append(
            {
                "K": K,
                "core_H_required": 3 * K,
                "core_B_formula": f"{5*K*(K-1)//2}+{6-K}*delta-1",
                "strict_integer_B_upper": integer_B_upper,
                "positive_delta_values_not_removed_by_continuous_bound": possible_positive_deltas,
                "coarse_exact_core_count": sum(
                    1 for core in partitions_desc(5 * K) if 5 not in core
                ),
                "coarse_target_pair_count": 0,
            }
        )

    assert left_rows[0]["positive_delta_values_not_removed_by_continuous_bound"] == []
    assert left_rows[1]["positive_delta_values_not_removed_by_continuous_bound"] == [1]

    # The two-piece refinement of the K=2 left S0-2 neighbour is excluded at
    # every scale.  delta=0 would require coarse parts m,10-m with B=4 and
    # H=6; B=4 forces m in {3,4,6,7}, all of which have H=5.  delta=1 would
    # require B=8, while one pair has B<=5.
    coarse_two_piece = []
    for m in range(1, 10):
        if m == 5:
            continue
        B = m * (10 - m) // 5
        H = floor_over_sqrt10(2 * m) + floor_over_sqrt10(2 * (10 - m))
        coarse_two_piece.append({"parts": [m, 10 - m], "B": B, "H": H})
    assert not any(row["B"] == 4 and row["H"] == 6 for row in coarse_two_piece)

    # Close the remaining K=2, delta=1 multi-piece layer.  Put u_i=p_i/k,
    # m_i=floor(u_i), theta_i=u_i-m_i.  Then sum m_i=9 and sum theta_i=1.
    # If B=8, the continuous pair sum forces sum u_i^2<=20, hence
    # sum m_i^2<=20.  Only the following eight integer partitions of 9 can
    # occur (zero m_i do not change the list and can never contribute to H).
    # We check the exact minimum theta mass needed to raise H from its value
    # at the integer lower endpoints to 6.
    with localcontext() as context:
        context.prec = 100
        root10 = Decimal(10).sqrt()
        threshold_m1 = root10 / 2 - 1  # floor(2u/sqrt10): 0 -> 1
        threshold_m3 = root10 - 3  # floor(2u/sqrt10): 1 -> 2
        k2_delta1_patterns = []
        for integer_parts in partitions_desc(9):
            square_sum = sum(value * value for value in integer_parts)
            if square_sum > 20:
                continue
            baseline_H = sum(floor_over_sqrt10(2 * value) for value in integer_parts)
            upgrades_needed = 6 - baseline_H
            upgrade_costs = [threshold_m3 for value in integer_parts if value == 3]
            upgrade_costs += [threshold_m1 for value in integer_parts if value == 1]
            upgrade_costs.sort()
            if upgrades_needed <= len(upgrade_costs):
                minimum_theta = sum(upgrade_costs[:upgrades_needed], Decimal(0))
                reason = "minimum theta mass exceeds 1" if minimum_theta > 1 else "potential"
            else:
                minimum_theta = None
                reason = "not enough coordinates can cross an H threshold"
            k2_delta1_patterns.append(
                {
                    "integer_parts": list(integer_parts),
                    "square_sum": square_sum,
                    "baseline_H": baseline_H,
                    "upgrades_needed": upgrades_needed,
                    "minimum_theta_mass": None if minimum_theta is None else str(minimum_theta),
                    "exclusion_reason": reason,
                }
            )
        assert len(k2_delta1_patterns) == 8
        assert all(row["exclusion_reason"] != "potential" for row in k2_delta1_patterns)

    # Simultaneous left/right replacement identity.  It shows that at large s
    # any near-target construction must have both F_left=18 and delta_right=0.
    # The latter forces all right core numerators to be divisible by k2, so a
    # genuinely fine simultaneous counterexample can be fine only on the left.
    simultaneous_rows = []
    for K in range(1, 11):
        constant_upper = 13 + math.isqrt(360 * K * K) - 17 * K
        # floor(6K sqrt(10)) = floor(sqrt(360 K^2)).
        simultaneous_rows.append(
            {
                "right_K": K,
                "constant_upper_if_linear_coefficient_at_most_minus_one": constant_upper,
                "sufficient_condition_for_D_at_most_minus_2": f"s-K>{constant_upper + 1}",
                "equivalent_s_lower_bound": K + constant_upper + 2,
            }
        )

    payload = {
        "metadata": {
            "scope": "symbolic constraints for one-sided exact-K fine-grid replacements around A6; simultaneous left/right fine changes are not fully covered",
            "scales": "all positive integer k5,k2",
        },
        "right_only_lemma": {
            "definitions": "Q=(2k)^(s-K) union core, sum(core)=2kK; delta=sum(q mod k)/k, B=sum floor(q_i q_j/(2k^2)), H=sum floor(5q_i/(k sqrt(10)))",
            "exact_difference": "D=-delta*(s-K)+B+6H-K^2-17K",
            "bounds": "B<=K^2-1, H<=floor(K sqrt(10))",
            "consequence": "if s-K>6 floor(K sqrt(10))-17K, every delta>=1 has D<=-2; delta=0 means every core numerator is divisible by k and reduces exactly to the coarse grid",
            "K_1_to_10": right_rows,
        },
        "left_only_lemma": {
            "global_sign": "F<=floor(6 sqrt(10))=18 and A<=89; hence for s>=16, D=(A-75)+s(F-18)=-1 forces (A,F)=(74,18)",
            "definitions": "P=(5k)^(6-K) union core, sum(core)=5kK; delta=sum(p mod k)/k, B=sum floor(p_i p_j/(5k^2)), H=sum floor(2p_i/(k sqrt(10)))",
            "necessary_equations": "H=3K and B=5*C(K,2)+(6-K)*delta-1",
            "delta_zero": "delta=0 forces every core numerator divisible by k, hence a coarse-grid core; exhaustive coarse cores for K=1..6 contain no target pair",
            "K_1_to_6": left_rows,
            "strong_cases": {
                "K1": "continuous B upper already excludes every positive delta; therefore all scales reduce to the coarse zero result",
                "K2": "the only unresolved genuinely fine residue layer is delta=1 with (B,H)=(8,6)",
                "K2_two_piece_core": "excluded for every scale: delta=0 coarse B=4 candidates have H=5, while delta=1 has one-pair B<=5<8",
                "K2_delta1_all_core_sizes": "fully excluded: B=8 would force sum(u_i^2)<=20; the eight possible integer-part patterns of sum floor(u_i)=9 cannot attain H=6 with total fractional mass 1",
            },
            "K2_delta1_integer_pattern_certificate": k2_delta1_patterns,
        },
        "simultaneous_lemma": {
            "exact_difference": "D=(F_left-18-delta_right)*(s-K)+(A_left-75)+B_right+C_cross-K^2-17K",
            "bounds": "A_left<=89, B_right<=K^2-1, C_cross<=floor(6K sqrt(10))",
            "consequence": "under the displayed sufficient condition, D=-1 forces F_left=18 and delta_right=0; hence the right core is coarse at every scale",
            "K_1_to_10": simultaneous_rows,
            "minimal_genuine_fine_counterexample": "right core coarse, left F=18, and left delta>0 (otherwise the complete coarse two-grid theorem applies)",
        },
        "interpretation": "the repeated numerical S0-2 ceiling is not merely empirical: right fine residues suffer a loss linear in s; left K=1 and K=2 are now closed for every scale; and simultaneous near-target refinements at large s are forced to be fine only on the left.",
    }

    _ws.output_path("verify/a6_scale_symbolic_constraints.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6 细尺度替换的符号与模约束",
        "",
        "## 右侧替换：小 K 已从暴力零结果升级为全尺度结论",
        "",
        "写右核心总和为 `2kK`，`delta=sum(q mod k)/k`。相对 A6 顶分的精确差为",
        "",
        "`D=-delta*(s-K)+B+6H-K^2-17K`. ",
        "",
        "由 `B<=K^2-1`、`H<=floor(Ksqrt(10))`，若"
        " `s-K>6floor(Ksqrt(10))-17K`，则任意 `delta>=1` 都有 `D<=-2`。"
        "而 `delta=0` 强迫所有核心分子都被 k 整除，精确退化到粗网格。"
        "对本轮 `s=233,2075,K<=10` 全部满足此条件，因此右侧细化不可能补上1分。",
        "",
        "## 左侧替换：反例被压到有限余数层",
        "",
        "对 `s>=16`，`F<=18,A<=89` 迫使命中 `S0-1` 必须恰有 `(A,F)=(74,18)`。"
        "若左核心总和为 `5kK`，则必要条件为",
        "",
        "`H=3K`,  `B=5*C(K,2)+(6-K)*delta-1`,  `delta=sum(p mod k)/k`. ",
        "",
        "`delta=0` 同样退化到已排除的粗网格。K=1 的全部正余数层由连续上界直接排除；"
        "K=2 只剩唯一候选层 `delta=1,(B,H)=(8,6)`，但它也可以完全封掉："
        "`B=8` 迫使 `sum u_i^2<=20`；把 `m_i=floor(u_i)` 分拆9，只剩8个平方和不超过20的整数型。"
        "逐型计算把 `H` 提到6所需的最小总小数质量，或可升级坐标数不足，或严格超过"
        " `sum frac(u_i)=1`。故左K=2的任意多块细化在所有尺度上都不能补1分。",
        "",
        "## 同时左右细化",
        "",
        "一般差分为 `D=(F_left-18-delta_right)(s-K)+(A-75)+B+C-K^2-17K`。"
        "用 `A<=89,B<=K^2-1,C<=floor(6Ksqrt(10))`，对 s=233/2075 与当前K≤10，"
        "若 `F_left<18` 或 `delta_right>0` 都会直接落到 `S0-2` 以下。"
        "所以任何最小反例必须满足左 `F=18`、右核心完全粗化；若左也粗化，则被旧粗网格定理排除。"
        "这把尚存的同时细化问题压成“右侧粗核心 + 左侧正余数层”。",
        "",
    ]
    _ws.output_path("verify/A6_SCALE_SYMBOLIC_CONSTRAINTS.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "right_K_checked": len(right_rows),
                "left_K_checked": len(left_rows),
                "left_K2_candidate_delta_layers_before_pattern_certificate": left_rows[1][
                    "positive_delta_values_not_removed_by_continuous_bound"
                ],
                "left_K2_remaining_delta_layers": [],
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
