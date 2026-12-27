#!/usr/bin/env python3
"""Bounded extra-square-class search under the A6 cost budget."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from decimal import Decimal, localcontext

S_VALUES = list(range(3, 13)) + [233, 2075]
EXTRA_RADICANDS = (3, 6)
MAX_SQRT5_COUNT = 12
MAX_EXTRA_COUNT = 12


def floor_sqrt_product(a: int, b: int) -> int:
    return math.isqrt(a * b)


def exact_score(n2: int, n5: int, nc: int, c: int) -> int:
    return (
        2 * n2 * (n2 - 1) // 2
        + 5 * n5 * (n5 - 1) // 2
        + c * nc * (nc - 1) // 2
        + floor_sqrt_product(2, 5) * n2 * n5
        + floor_sqrt_product(2, c) * n2 * nc
        + floor_sqrt_product(5, c) * n5 * nc
    )


def search_at_precision(s: int, c: int, precision: int) -> dict[str, object]:
    with localcontext() as context:
        context.prec = precision
        roots = {value: Decimal(value).sqrt() for value in (2, 3, 5, 6)}
        budget = 6 * roots[5] + s * roots[2]
        target = s * s + 17 * s + 74
        top = target + 1
        tested = 0
        exact = []
        overruns = []
        best: dict[str, object] | None = None
        minimum_feasible_slack: Decimal | None = None
        minimum_next_overshoot: Decimal | None = None
        boundary_max_n2 = []
        for n5 in range(MAX_SQRT5_COUNT + 1):
            for nc in range(1, MAX_EXTRA_COUNT + 1):
                remaining = budget - n5 * roots[5] - nc * roots[c]
                if remaining < 0:
                    continue
                max_n2 = int(remaining / roots[2])
                boundary_max_n2.append((n5, nc, max_n2))
                slack = remaining - max_n2 * roots[2]
                overshoot = (max_n2 + 1) * roots[2] - remaining
                minimum_feasible_slack = (
                    slack if minimum_feasible_slack is None else min(minimum_feasible_slack, slack)
                )
                minimum_next_overshoot = (
                    overshoot
                    if minimum_next_overshoot is None
                    else min(minimum_next_overshoot, overshoot)
                )
                for n2 in range(max_n2 + 1):
                    tested += 1
                    score = exact_score(n2, n5, nc, c)
                    cost = n2 * roots[2] + n5 * roots[5] + nc * roots[c]
                    record = {
                        "n2": n2,
                        "n5": n5,
                        "n_extra": nc,
                        "extra_radicand": c,
                        "score": score,
                        "cost": str(cost),
                        "budget_slack": str(budget - cost),
                    }
                    if best is None or score > int(best["score"]):
                        best = record
                    if score == target:
                        exact.append(record)
                    if score > top:
                        overruns.append(record)
        assert (
            best is not None
            and minimum_feasible_slack is not None
            and minimum_next_overshoot is not None
        )
        return {
            "s": s,
            "extra_radicand": c,
            "precision": precision,
            "budget": str(budget),
            "target": target,
            "top": top,
            "tested_construction_count": tested,
            "boundary_max_n2": boundary_max_n2,
            "minimum_feasible_budget_slack": str(minimum_feasible_slack),
            "minimum_infeasible_next_n2_overshoot": str(minimum_next_overshoot),
            "exact_target_count": len(exact),
            "exact_target_witnesses": exact,
            "overrun_count": len(overruns),
            "overruns": overruns,
            "best": best,
        }


def main() -> None:
    records = []
    for s in S_VALUES:
        for c in EXTRA_RADICANDS:
            low = search_at_precision(s, c, 120)
            high = search_at_precision(s, c, 180)
            if low["boundary_max_n2"] != high["boundary_max_n2"]:
                raise AssertionError(f"precision-dependent budget classification at s={s}, c={c}")
            for key in ("tested_construction_count", "exact_target_count", "overrun_count"):
                if low[key] != high[key]:
                    raise AssertionError(f"precision-dependent result {key} at s={s}, c={c}")
            if (
                low["best"]["n2"],
                low["best"]["n5"],
                low["best"]["n_extra"],
                low["best"]["score"],
            ) != (
                high["best"]["n2"],
                high["best"]["n5"],
                high["best"]["n_extra"],
                high["best"]["score"],
            ):
                raise AssertionError(f"precision-dependent best construction at s={s}, c={c}")
            del high["boundary_max_n2"]
            high["precision_cross_check"] = (
                "120-digit and 180-digit feasible-boundary classifications identical"
            )
            records.append(high)

    if any(int(record["exact_target_count"]) for record in records):
        raise AssertionError(
            "unexpected S0-1 witness; inspect before publishing the zero-result summary"
        )
    for s in [value for value in S_VALUES if value >= 6]:
        sqrt3 = next(r for r in records if r["s"] == s and r["extra_radicand"] == 3)
        sqrt6 = next(r for r in records if r["s"] == s and r["extra_radicand"] == 6)
        assert (
            sqrt3["best"]["n2"],
            sqrt3["best"]["n5"],
            sqrt3["best"]["n_extra"],
            sqrt3["best"]["score"],
        ) == (s + 7, 0, 2, s * s + 17 * s + 73)
        assert (
            sqrt6["best"]["n2"],
            sqrt6["best"]["n5"],
            sqrt6["best"]["n_extra"],
            sqrt6["best"]["score"],
        ) == (s + 6, 0, 2, s * s + 17 * s + 72)

    payload = {
        "metadata": {
            "families": "(sqrt(2))^n2 union (sqrt(5))^n5 union (sqrt(c))^nc",
            "s_values": S_VALUES,
            "extra_radicands": list(EXTRA_RADICANDS),
            "bounds": {
                "n5": [0, MAX_SQRT5_COUNT],
                "n_extra": [1, MAX_EXTRA_COUNT],
                "n2": "all nonnegative values within budget",
            },
            "budget": "6*sqrt(5)+s*sqrt(2)",
            "scope_warning": "finite pure-radical count search only; does not cover rational tails or arbitrary extra-class coordinates",
        },
        "summary": {
            "record_count": len(records),
            "tested_construction_count": sum(int(r["tested_construction_count"]) for r in records),
            "exact_top_minus_one_witness_count": sum(int(r["exact_target_count"]) for r in records),
            "records_with_score_above_A6_top": sum(int(r["overrun_count"]) > 0 for r in records),
        },
        "records": records,
    }
    _ws.output_path("verify/a6_extra_radical_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6 预算内额外平方类定向搜索",
        "",
        f"枚举 `(sqrt(2))^n2,(sqrt(5))^n5,(sqrt(c))^nc`，其中 `c in {EXTRA_RADICANDS}`、"
        f"`0<=n5<={MAX_SQRT5_COUNT}`、`1<=nc<={MAX_EXTRA_COUNT}`，而 `n2` 遍历预算内全部非负整数。"
        f"总计 **{payload['summary']['tested_construction_count']:,}** 个构造；120位与180位预算边界分类完全一致。",
        "",
        "所有记录中 `S0-1` 见证为 **0**。对 `s>=6`，加入 sqrt(3) 的最佳受限构造恒为"
        "`(sqrt(2))^(s+7),(sqrt(3))^2`，得分 `S0-2`；其预算余量为"
        "`6sqrt(5)-7sqrt(2)-2sqrt(3)>0`。加入 sqrt(6) 时最佳得分为 `S0-3`。",
        "",
        "小参数例外：s=3 的 sqrt(3) 切片有另一种达到 S0 的构造；s=4,5 的有限搜索中存在超过 A6 基准分的构造，说明这些低位 A6 切片本就不是该受限族的上包络。",
        "",
        "这是额外平方类的纯根号、小块数定向零结果，不是三平方类一般网格或全实域排除。",
        "",
    ]
    _ws.output_path("verify/A6_EXTRA_RADICAL_SEARCH.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
