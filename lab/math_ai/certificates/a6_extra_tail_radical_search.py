#!/usr/bin/env python3
"""Search a bounded third square-class block with one same-class tail.

The searched family is

    (sqrt(2))^n2, (sqrt(5))^n5, (sqrt(a))^r, c/sqrt(a),

under the A6 cost budget.  The third block has support r+1<=6.  For fixed
(a,r,c,n5), the score is a monotone quadratic in n2, so both the budget-best
candidate and the exact target equation are checked without scanning all n2.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import hashlib
import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction

from math_ai.certificates._mixed_exact import floor_ratio_sqrt

S_VALUES = list(range(3, 13)) + [233, 2075]
MAX_RADICAND = 50
MAX_TAIL_MULTIPLE = 3
MAX_SQRT5_COUNT = 12
MAX_EXTRA_CORE_COUNT = 5


def is_squarefree(value: int) -> bool:
    factor = 2
    while factor * factor <= value:
        if value % (factor * factor) == 0:
            return False
        factor += 1
    return True


RADICANDS = tuple(a for a in range(3, MAX_RADICAND + 1) if a != 5 and is_squarefree(a))


def fractional_sqrt_lower_bound(multiplier: int, a: int) -> Fraction:
    """Rational lower bound for frac(sqrt(multiplier*a))."""
    value = multiplier * a
    integer = math.isqrt(value)
    if integer * integer == value:
        return Fraction(0)
    # sqrt(value)-integer = (value-integer^2)/(sqrt(value)+integer), and
    # sqrt(value)<integer+1 makes the denominator <2*integer+1.
    return Fraction(value - integer * integer, 2 * integer + 1)


def score_coefficients(a: int, r: int, c: int, n5: int) -> tuple[int, int]:
    """Return B,C with score(n2)=n2^2+B*n2+C."""
    cross_two = r * math.isqrt(2 * a) + floor_ratio_sqrt(2 * c, 2 * a)
    cross_five = r * math.isqrt(5 * a) + floor_ratio_sqrt(5 * c, 5 * a)
    B = -1 + 3 * n5 + cross_two
    C = 5 * n5 * (n5 - 1) // 2 + a * r * (r - 1) // 2 + r * c + n5 * cross_five
    return B, C


def exact_target_n2(B: int, C: int, target: int, maximum: int) -> list[int]:
    discriminant = B * B - 4 * (C - target)
    if discriminant < 0:
        return []
    root = math.isqrt(discriminant)
    if root * root != discriminant:
        return []
    answers = []
    for numerator in (-B + root, -B - root):
        if numerator % 2 == 0:
            n2 = numerator // 2
            if 0 <= n2 <= maximum and n2 * n2 + B * n2 + C == target:
                answers.append(n2)
    return sorted(set(answers))


def search(s: int, precision: int) -> dict[str, object]:
    with localcontext() as context:
        context.prec = precision
        roots = {a: Decimal(a).sqrt() for a in (2, 5, *RADICANDS)}
        budget = 6 * roots[5] + s * roots[2]
        top = s * s + 17 * s + 75
        target = top - 1
        digest = hashlib.sha256()
        tested = 0
        exact = []
        best: dict[str, object] | None = None
        overrun_count = 0
        overruns = []
        min_slack: Decimal | None = None
        min_overshoot: Decimal | None = None
        for a in RADICANDS:
            root_a = roots[a]
            for r in range(1, MAX_EXTRA_CORE_COUNT + 1):
                for c in range(1, MAX_TAIL_MULTIPLE * a + 1):
                    extra_cost = r * root_a + Decimal(c) / root_a
                    for n5 in range(MAX_SQRT5_COUNT + 1):
                        remaining = budget - extra_cost - n5 * roots[5]
                        if remaining < 0:
                            continue
                        max_n2 = int(remaining / roots[2])
                        tested += 1
                        digest.update(f"{a},{r},{c},{n5},{max_n2};".encode("ascii"))
                        slack = remaining - max_n2 * roots[2]
                        overshoot = (max_n2 + 1) * roots[2] - remaining
                        min_slack = slack if min_slack is None else min(min_slack, slack)
                        min_overshoot = (
                            overshoot if min_overshoot is None else min(min_overshoot, overshoot)
                        )
                        B, C = score_coefficients(a, r, c, n5)
                        score = max_n2 * max_n2 + B * max_n2 + C
                        cost = max_n2 * roots[2] + n5 * roots[5] + extra_cost
                        record = {
                            "a": a,
                            "extra_core_count": r,
                            "tail_numerator_c": c,
                            "n5": n5,
                            "n2": max_n2,
                            "score": score,
                            "cost": str(cost),
                            "budget_slack": str(budget - cost),
                        }
                        if best is None or score > int(best["score"]):
                            best = record
                        if score > top:
                            overrun_count += 1
                            if len(overruns) < 20:
                                overruns.append(record)
                        for n2 in exact_target_n2(B, C, target, max_n2):
                            exact_cost = n2 * roots[2] + n5 * roots[5] + extra_cost
                            exact.append(
                                {
                                    "a": a,
                                    "extra_core_count": r,
                                    "tail_numerator_c": c,
                                    "n5": n5,
                                    "n2": n2,
                                    "score": target,
                                    "cost": str(exact_cost),
                                    "budget_slack": str(budget - exact_cost),
                                }
                            )
        assert best is not None and min_slack is not None and min_overshoot is not None
        return {
            "s": s,
            "precision": precision,
            "budget": str(budget),
            "top": top,
            "target": target,
            "parameter_tuple_count": tested,
            "budget_boundary_digest": digest.hexdigest(),
            "minimum_feasible_slack": str(min_slack),
            "minimum_next_n2_overshoot": str(min_overshoot),
            "exact_target_count": len(exact),
            "exact_target_witnesses": exact,
            "best": best,
            "overrun_count": overrun_count,
            "overruns_first_20": overruns,
        }


def main() -> None:
    records = []
    for s in S_VALUES:
        low = search(s, 120)
        high = search(s, 180)
        for key in (
            "parameter_tuple_count",
            "budget_boundary_digest",
            "exact_target_count",
            "overrun_count",
        ):
            if low[key] != high[key]:
                raise AssertionError(f"precision-dependent {key} at s={s}")
        best_key = ("a", "extra_core_count", "tail_numerator_c", "n5", "n2", "score")
        if tuple(low["best"][key] for key in best_key) != tuple(
            high["best"][key] for key in best_key
        ):
            raise AssertionError(f"precision-dependent best at s={s}")
        high["precision_cross_check"] = (
            "120-digit and 180-digit boundary digests and outcomes identical"
        )
        records.append(high)

    delta2, delta2_a = min((fractional_sqrt_lower_bound(2, a), a) for a in RADICANDS)
    delta5, delta5_a = min((fractional_sqrt_lower_bound(5, a), a) for a in RADICANDS)
    assert delta2 == Fraction(1, 19) and delta2_a == 41
    assert delta5 == Fraction(1, 27) and delta5_a == 34

    payload = {
        "metadata": {
            "family": "(sqrt(2))^n2, (sqrt(5))^n5, (sqrt(a))^r, c/sqrt(a)",
            "s_values": S_VALUES,
            "squarefree_extra_radicands": list(RADICANDS),
            "bounds": {
                "a_max": MAX_RADICAND,
                "extra_support_r_plus_one_max": MAX_EXTRA_CORE_COUNT + 1,
                "tail_numerator": f"1<=c<={MAX_TAIL_MULTIPLE}*a",
                "n5": [0, MAX_SQRT5_COUNT],
                "n2": "all nonnegative values within the A6 budget",
            },
            "scope_warning": "finite one-tail third-block family, not a general three-square-class grid or real-domain proof",
        },
        "summary": {
            "record_count": len(records),
            "parameter_tuple_count": sum(int(r["parameter_tuple_count"]) for r in records),
            "exact_top_minus_one_witness_count": sum(int(r["exact_target_count"]) for r in records),
            "records_with_overrun": sum(int(r["overrun_count"]) > 0 for r in records),
            "uniform_cross_loss_bounds": {
                "sqrt2_core_edge_loss_per_main_coordinate": f">={delta2}",
                "sqrt5_core_edge_loss_per_main_coordinate": f">={delta5}",
            },
        },
        "cross_loss_lemma": {
            "exact": (
                "For E=r*sqrt(a)+c/sqrt(a), the loss between the continuous sqrt(2)-to-E product "
                "and the sum of floors equals n2*(r*frac(sqrt(2a))+frac(2c/sqrt(2a))); "
                "the analogous sqrt(5) loss is n5*(r*frac(sqrt(5a))+frac(5c/sqrt(5a)))."
            ),
            "rational_bound_method": (
                "If m=floor(sqrt(N)) and N is nonsquare, frac(sqrt(N))=(N-m^2)/(sqrt(N)+m) "
                "> (N-m^2)/(2m+1)."
            ),
            "searched_range_minima": {
                "sqrt2": {"lower_bound": str(delta2), "attaining_bound_index_a": delta2_a},
                "sqrt5": {"lower_bound": str(delta5), "attaining_bound_index_a": delta5_a},
            },
            "consequence": "every third-block core point forces cross-floor loss > n2/19+n5/27 on the searched radicand range (tail fractional losses only add)",
        },
        "records": records,
    }
    _ws.output_path("verify/a6_extra_tail_radical_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    large = [r for r in records if r["s"] in (233, 2075)]
    lines = [
        "# A6 第三平方类单尾块搜索",
        "",
        f"搜索 `{payload['metadata']['family']}`，平方自由 `3<=a<={MAX_RADICAND}`（排除原类5），"
        f"第三块支撑 `r+1<=6`，`1<=c<={MAX_TAIL_MULTIPLE}a`，`n5<=12`，且 n2 覆盖预算内全部整数。"
        f"共检查 **{payload['summary']['parameter_tuple_count']:,}** 个 `(a,r,c,n5)` 预算边界；"
        "每个精确目标用整数二次方程判定，120位与180位结果一致。",
        "",
        f"`S0-1` 见证总数：**{payload['summary']['exact_top_minus_one_witness_count']}**。",
        "",
        "| s | S0 | best score | deficit | best (a,r,c,n5,n2) |",
        "|---:|---:|---:|---:|---|",
    ]
    for record in records:
        best = record["best"]
        lines.append(
            f"| {record['s']} | {record['top']} | {best['score']} | {record['top']-best['score']} | "
            f"({best['a']},{best['extra_core_count']},{best['tail_numerator_c']},{best['n5']},{best['n2']}) |"
        )
    lines.extend(
        [
            "",
            "对 s=233 与2075，该受限族也没有缺一见证；具体最优型、预算余量及所有低位 overrun 计数见 JSON。"
            "结论只覆盖一个第三平方类的单尾块和所列参数上界。",
            "",
            "## 可证明的交叉损失",
            "",
            "若第三块成本为 `E=r*sqrt(a)+c/sqrt(a)`，则它与 n2 个 `sqrt(2)` 主块之间，"
            "相对未取 floor 的精确损失为",
            "",
            "`n2 * (r*frac(sqrt(2a)) + frac(2c/sqrt(2a)))`，",
            "",
            "sqrt(5) 侧同理。在本次全部平方自由 `a<=50` 中，用"
            "`sqrt(N)-m=(N-m^2)/(sqrt(N)+m)>(N-m^2)/(2m+1)` 可严格得到"
            "`frac(sqrt(2a))>1/19`、`frac(sqrt(5a))>1/27`。因此每个第三类核心点至少造成"
            "`n2/19+n5/27` 的连续交叉损失；单尾的两个分数部分只会继续增加损失。",
            "",
        ]
    )
    _ws.output_path("verify/A6_EXTRA_TAIL_RADICAL_SEARCH.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
