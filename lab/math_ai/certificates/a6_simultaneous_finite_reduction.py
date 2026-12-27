#!/usr/bin/env python3
"""Finite reduction of the remaining simultaneous A6 fine-grid cases."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from decimal import Decimal, localcontext

from math_ai.certificates.mixed_hole_full_integer_proof import floor_over_sqrt10, partitions_desc
from math_ai.certificates._mixed_exact import pairwise_floor_sum

MAX_LEFT_L = 4
MAX_RIGHT_K = 10


def left_B_upper(L: int) -> int:
    # H=3L and u rational imply sum u_i^2 > (5/2)*sum h_i^2
    # >=(5/2)*3L=(15/2)L.
    strict_bound = Decimal(5 * L * L) / 2 - Decimal(3 * L) / 4
    return math.ceil(strict_bound) - 1


def skeletons(L: int, delta: int, B_min: int, root10: Decimal) -> list[dict[str, object]]:
    square_upper = 25 * L * L - 10 * B_min
    result = []
    for parts in partitions_desc(5 * L - delta):
        square_sum = sum(value * value for value in parts)
        if square_sum > square_upper:
            continue
        baseline_H = sum(floor_over_sqrt10(2 * value) for value in parts)
        upgrades_needed = 3 * L - baseline_H
        costs = []
        for value in parts:
            h = floor_over_sqrt10(2 * value)
            threshold = Decimal(h + 1) * root10 / 2 - Decimal(value)
            if 0 < threshold < 1:
                costs.append(threshold)
        costs.sort()
        if not 0 <= upgrades_needed <= len(costs):
            continue
        minimum = sum(costs[:upgrades_needed], Decimal(0))
        if minimum <= delta:
            result.append(
                {
                    "integer_skeleton": list(parts),
                    "square_sum": square_sum,
                    "baseline_H": baseline_H,
                    "upgrades_needed": upgrades_needed,
                    "minimum_fractional_mass_for_H": str(minimum),
                }
            )
    return result


def main() -> None:
    with localcontext() as context:
        context.prec = 100
        root10 = Decimal(10).sqrt()
        all_cells = []
        surviving_cells = []
        excluded_by_L = {1: 0, 2: 0, 3: 0, 4: 0}
        for L in range(1, MAX_LEFT_L + 1):
            Bmax = left_B_upper(L)
            for K in range(1, MAX_RIGHT_K + 1):
                for right in partitions_desc(2 * K):
                    if 2 in right:
                        continue
                    B_right = pairwise_floor_sum(right, 2)
                    G_right = sum(floor_over_sqrt10(5 * q) for q in right)
                    # Since sum u_i=5L, sum_i floor(q*u_i/sqrt10)
                    # <=floor(5L*q/sqrt10), separately for each q.
                    Jmax = sum(floor_over_sqrt10(5 * L * q) for q in right)
                    for delta in range(1, 5 * L):
                        target_B_plus_J = (
                            -1
                            + 5 * L * (L - 1) // 2
                            + (6 - L) * delta
                            - B_right
                            - (6 - L) * G_right
                            + K * K
                            + 17 * K
                        )
                        Bmin = target_B_plus_J - Jmax
                        if Bmin > Bmax:
                            break
                        cell = {
                            "left_K": L,
                            "right_K": K,
                            "right_core": list(right),
                            "delta_left": delta,
                            "B_left_upper": Bmax,
                            "J_upper": Jmax,
                            "target_B_plus_J": target_B_plus_J,
                            "B_left_minimum_if_J_is_maximal": Bmin,
                        }
                        all_cells.append(cell)
                        candidate_skeletons = skeletons(L, delta, Bmin, root10)
                        if candidate_skeletons:
                            cell["integer_skeletons"] = candidate_skeletons
                            surviving_cells.append(cell)
                        else:
                            excluded_by_L[L] += 1

        # L=1,2 are removed already by the continuous/H upper bounds.  L=3
        # has one provisional cell (K=2,right=(4),delta=1): there
        # J=sum floor(4u/sqrt10)=2H because the total fractional part of
        # x_i=2u_i/sqrt10 is 3sqrt(10)-9<1/2.  It would require B=19.
        # Then sum u_i^2<=35; the same skeleton upgrade test has no solution.
        l3 = [cell for cell in all_cells if cell["left_K"] == 3]
        assert len(l3) == 1
        assert l3[0]["right_core"] == [4] and l3[0]["delta_left"] == 1
        assert 0 < 3 * root10 - 9 < Decimal("0.5")
        l3_B_required = l3[0]["target_B_plus_J"] - 18
        assert l3_B_required == 19
        l3_patterns = skeletons(3, 1, l3_B_required, root10)
        assert l3_patterns == []
        surviving_cells = [cell for cell in surviving_cells if cell["left_K"] != 3]

    assert not any(cell["left_K"] in (1, 2, 3) for cell in surviving_cells)
    assert len(surviving_cells) == 10
    assert sum(len(cell["integer_skeletons"]) for cell in surviving_cells) == 41

    payload = {
        "metadata": {
            "scope": (
                "simultaneous fine grids after the large-s lemma forces the right core to be coarse; "
                f"left exact L<={MAX_LEFT_L}, right exact K<={MAX_RIGHT_K}"
            ),
            "warning": "the final L=4 fractional cells are a finite necessary domain, not yet a proof of infeasibility for every rational scale",
        },
        "bounds": {
            "left_B_from_H": "H=3L implies sum u_i^2>(15/2)L, hence B_left<=(ceil(5L^2/2-3L/4)-1)",
            "separable_cross": "J<=sum_{q in R} floor(5L*q/sqrt(10))",
            "integer_skeleton": "m_i=floor(u_i), sum m_i=5L-delta; B>=Bmin implies sum m_i^2<=25L^2-10Bmin; H threshold upgrades must fit in fractional mass delta",
        },
        "summary": {
            "provisional_cells_before_skeleton_filter": len(all_cells),
            "L1_L2_L3_remaining_cells": 0,
            "L4_remaining_fractional_cells": len(surviving_cells),
            "L4_integer_skeleton_count": sum(
                len(cell["integer_skeletons"]) for cell in surviving_cells
            ),
            "excluded_by_integer_skeleton_filter": excluded_by_L,
        },
        "L3_final_exclusion": {
            "only_cell": l3[0],
            "cross_identity": "for right core (4), J=2H=18 because sum frac(2u/sqrt10)=3sqrt10-9<1/2",
            "required_B": 19,
            "consequence": "B=19 forces sum u^2<=35, but all integer skeletons sum m=14,sum m^2<=35 require more than delta=1 fractional mass to attain H=9",
        },
        "L4_remaining_cells": surviving_cells,
    }
    _ws.output_path("verify/a6_simultaneous_finite_reduction.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6 同时细化的有限化证书",
        "",
        "在大 s 符号引理已迫使右核心粗化后，对左 `K<=4`、右 `K<=10` 做尺度无关上界。"
        "利用 `H=3L` 得到更强的左内部界，并按每个右核心分量分别取 cross-floor 上界。",
        "",
        "结果：左K=1、2全部解析排除；左K=3只剩 `(right K=2,core=(4),delta=1)`，"
        "但此时 `J=2H=18`，目标要求 `B=19`，29个可能整数骨架的阈值质量检查全部矛盾，因此K=3也封口。",
        "",
        "左K=4最终只剩 **10** 个 `(right K, right core, delta)` 单元、合计 **41** 个正整数骨架。"
        "每个骨架的分数阈值、最小H升级质量与所需 `B+J` 均列在JSON中。"
        "这已是有限的尺度无关必要域，但尚需处理骨架内部的连续/有理小数分配，不能误称完整证明。",
        "",
    ]
    _ws.output_path("verify/A6_SIMULTANEOUS_FINITE_REDUCTION.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
