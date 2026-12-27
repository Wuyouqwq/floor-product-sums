#!/usr/bin/env python3
"""Parametric, exact large-s exclusion for the bounded A6 third-block family.

For fixed (a,r,c,n5), write the score as n2^2+B*n2+C.  Equality to
S0(s)-1=s^2+17s+74 is equivalent to

  (2*n2+B-(2*s+17)) (2*n2+B+(2*s+17)) = B^2+7-4*C.

Thus a nonzero fixed right hand side leaves only finitely many factor pairs;
the zero case is the only possible infinite family.  Cost feasibility is
checked independently at 120 and 180 decimal digits.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from decimal import Decimal, localcontext

from math_ai.certificates.a6_extra_tail_radical_search import (
    MAX_EXTRA_CORE_COUNT,
    MAX_SQRT5_COUNT,
    MAX_TAIL_MULTIPLE,
    RADICANDS,
    score_coefficients,
)


def signed_divisors(value: int) -> list[int]:
    assert value != 0
    answer: list[int] = []
    magnitude = abs(value)
    for divisor in range(1, math.isqrt(magnitude) + 1):
        if magnitude % divisor:
            continue
        quotient = magnitude // divisor
        answer.extend((divisor, -divisor))
        if quotient != divisor:
            answer.extend((quotient, -quotient))
    return sorted(set(answer))


def budget_shift(a: int, r: int, c: int, n5: int, precision: int) -> int:
    """Return h with max feasible n2=s+h for every integer s."""
    with localcontext() as context:
        context.prec = precision
        root2 = Decimal(2).sqrt()
        root5 = Decimal(5).sqrt()
        root_a = Decimal(a).sqrt()
        residual = (Decimal(6 - n5) * root5 - Decimal(r) * root_a - Decimal(c) / root_a) / root2
        return math.floor(residual)


def enumerate_parameter(a: int, r: int, c: int, n5: int) -> dict[str, object]:
    B, C = score_coefficients(a, r, c, n5)
    invariant = B * B + 7 - 4 * C
    h120 = budget_shift(a, r, c, n5, 120)
    h180 = budget_shift(a, r, c, n5, 180)
    if h120 != h180:
        raise AssertionError(f"precision-dependent budget shift: {(a,r,c,n5,h120,h180)}")

    solutions: list[dict[str, int]] = []
    infinite = False
    if invariant == 0:
        # Positive roots force 2*n2+B=2*s+17.  This is integral precisely
        # when B and 17 have the same parity, and is budget-feasible when
        # j=(17-B)/2 <= h.
        numerator = 17 - B
        if numerator % 2 == 0:
            j = numerator // 2
            infinite = j <= h180
    else:
        for x in signed_divisors(invariant):
            if invariant % x:
                continue
            y = invariant // x
            # y=2*n2+B+2*s+17 is strictly positive.
            if y <= 0:
                continue
            if (y - x - 34) % 4 or (x + y - 2 * B) % 4:
                continue
            s = (y - x - 34) // 4
            n2 = (x + y - 2 * B) // 4
            if s < 3 or n2 < 0 or n2 > s + h180:
                continue
            target = s * s + 17 * s + 74
            if n2 * n2 + B * n2 + C != target:
                raise AssertionError("factor reconstruction error")
            solutions.append({"s": s, "n2": n2, "j": n2 - s})

    # Since y>|2*s+17| for n2,B>=0, 2*s+17>|K| is a simple sufficient
    # exclusion condition.  max_s_not_excluded is an integer inclusive bound.
    max_s_not_excluded = max(2, (abs(invariant) - 17) // 2) if invariant else None
    return {
        "a": a,
        "extra_core_count": r,
        "tail_numerator_c": c,
        "n5": n5,
        "B": B,
        "C": C,
        "K": invariant,
        "budget_shift_h": h180,
        "infinite_target_family": infinite,
        "solutions": sorted(solutions, key=lambda item: (item["s"], item["n2"])),
        "max_s_not_excluded_by_simple_bound": max_s_not_excluded,
    }


def main() -> None:
    parameter_count = 0
    zero_invariants: list[dict[str, object]] = []
    solution_records: list[dict[str, object]] = []
    maximum_bound = -1
    maximum_bound_parameters: list[dict[str, int]] = []
    maximum_abs_invariant = -1

    for a in RADICANDS:
        for r in range(1, MAX_EXTRA_CORE_COUNT + 1):
            for c in range(1, MAX_TAIL_MULTIPLE * a + 1):
                for n5 in range(MAX_SQRT5_COUNT + 1):
                    parameter_count += 1
                    record = enumerate_parameter(a, r, c, n5)
                    invariant = int(record["K"])
                    abs_invariant = abs(invariant)
                    maximum_abs_invariant = max(maximum_abs_invariant, abs_invariant)
                    if invariant == 0:
                        zero_invariants.append(record)
                    if record["solutions"]:
                        solution_records.append(record)
                    bound = record["max_s_not_excluded_by_simple_bound"]
                    if bound is not None:
                        bound = int(bound)
                        params = {"a": a, "r": r, "c": c, "n5": n5, "K": invariant}
                        if bound > maximum_bound:
                            maximum_bound = bound
                            maximum_bound_parameters = [params]
                        elif bound == maximum_bound:
                            maximum_bound_parameters.append(params)

    exact_solutions = [
        {
            **{
                key: record[key]
                for key in (
                    "a",
                    "extra_core_count",
                    "tail_numerator_c",
                    "n5",
                    "B",
                    "C",
                    "K",
                    "budget_shift_h",
                )
            },
            **solution,
        }
        for record in solution_records
        for solution in record["solutions"]
    ]
    payload = {
        "metadata": {
            "family": "(sqrt(2))^n2, (sqrt(5))^n5, (sqrt(a))^r, c/sqrt(a)",
            "bounds": {
                "squarefree_a": list(RADICANDS),
                "r": [1, MAX_EXTRA_CORE_COUNT],
                "c": f"1..{MAX_TAIL_MULTIPLE}a",
                "n5": [0, MAX_SQRT5_COUNT],
                "n2": "all nonnegative budget-feasible integers",
                "s": "all integers >=3",
            },
            "scope_warning": "complete only for the displayed bounded one-tail third-block family",
        },
        "lemma": {
            "identity": "(2*n2+B-(2*s+17))*(2*n2+B+(2*s+17))=K, K=B^2+7-4*C",
            "finite_reduction": "For fixed parameters and K!=0, every equality is one of finitely many signed factor pairs x*y=K. If 2*s+17>|K|, equality is impossible.",
            "exception": "K=0 is the only possible infinite family; it additionally requires integer j=(17-B)/2 and j<=h, where max feasible n2=s+h.",
            "budget_stability": "h was independently computed at 120 and 180 decimal digits for every parameter tuple",
        },
        "summary": {
            "parameter_count": parameter_count,
            "zero_invariant_parameter_count": len(zero_invariants),
            "infinite_target_family_count": sum(
                bool(record["infinite_target_family"]) for record in zero_invariants
            ),
            "parameter_records_with_finite_solutions": len(solution_records),
            "exact_target_solution_count_all_s_ge_3": len(exact_solutions),
            "maximum_abs_K": maximum_abs_invariant,
            "uniform_simple_exclusion": f"s>{maximum_bound} excludes S0-1 for every searched parameter tuple",
            "remaining_finite_s_domain": [3, maximum_bound],
        },
        "maximum_bound_parameters": maximum_bound_parameters,
        "zero_invariants": zero_invariants,
        "exact_target_solutions": exact_solutions,
    }

    _ws.output_path("verify/a6_extra_tail_large_s_lemma.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6 固定第三块参数的充分大 s 排除引理",
        "",
        "固定 `(a,r,c,n5)` 后，写得分为 `n2^2+B*n2+C`。则命中 `S0(s)-1=s^2+17s+74` 等价于",
        "",
        "`(2*n2+B-(2*s+17)) (2*n2+B+(2*s+17)) = K := B^2+7-4C`. ",
        "",
        "若 `K!=0`，所有命中都来自 `K` 的有限个带符号因子对；特别地 `2s+17>|K|` 后自动排除。"
        "若 `K=0`，才可能出现对全部大 s 成立的族，此时还必须有整数 `j=(17-B)/2<=h`，"
        "其中预算上界恒为 `n2<=s+h`。",
        "",
        f"本次对 **{parameter_count:,}** 组有界参数及全部整数 `s>=3,n2>=0` 做了精确因子枚举；"
        f"`K=0` 参数 {len(zero_invariants)} 组，无穷命中族 "
        f"{payload['summary']['infinite_target_family_count']} 组，有限命中共 {len(exact_solutions)} 个。",
        "",
        f"统一的粗充分界为 **s>{maximum_bound}**；剩余有限域是 `3<=s<={maximum_bound}`。"
        "这只是所列 `a<=50,r<=5,c<=3a,n5<=12` 单尾第三块族的完整结论，不是任意第三块定理。",
        "",
        "精确例外、最大界参数和 120/180 位预算边界复核信息见同名 JSON。",
        "",
    ]
    _ws.output_path("verify/A6_EXTRA_TAIL_LARGE_S_LEMMA.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
