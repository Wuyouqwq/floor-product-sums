#!/usr/bin/env python3
"""Audit and document the sharp triangular-envelope lower bound for g(M)."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from decimal import Decimal, getcontext
from pathlib import Path


def lower(M: int) -> Decimal:
    getcontext().prec = 100
    return (Decimal(1) + Decimal(1 + 8 * M).sqrt()) / Decimal(2)


def upper(M: int) -> int:
    k = 1
    while k * (k - 1) // 2 < M:
        k += 1
    return k


def main() -> None:
    here = Path("research/verify")
    mixed_path = here / "multiradical_results.json"
    mixed = (
        json.loads(_ws.read_text(mixed_path, encoding="utf-8"))["records"]
        if _ws.data_is_file(mixed_path)
        else []
    )
    examples = []
    for item in mixed:
        M = int(item["score"])
        candidate = Decimal(item["cost_decimal_80"])
        lo = lower(M)
        examples.append(
            {
                "score": M,
                "lower_decimal_100": str(lo),
                "candidate_cost_decimal_80": str(candidate),
                "candidate_gap": str(candidate - lo),
                "upper_integer": upper(M),
                "inside_interval": lo <= candidate <= Decimal(upper(M)),
            }
        )
    payload = {
        "theorem": "For M>=1, (1+sqrt(1+8M))/2 <= g(M) <= ceil((1+sqrt(1+8M))/2).",
        "equality": "The lower bound is attained iff M is triangular; then the optimizer is the all-ones vector up to permutation and zeros.",
        "mixed_candidate_gaps": examples,
    }
    _ws.output_path(here / "bound_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# 三角包络界审计",
        "",
        "对 `M>=1`，令 `t` 为任一达到至少 M 的构造成本。合并所有乘积小于 1 的坐标后，正支撑数 `r<=floor(t)=k`，且得分不减。于是",
        "",
        "```text",
        "M <= Phi <= sum_{i<j} x_i*x_j",
        "  <= (r-1)t^2/(2r)",
        "  <= (k-1)t^2/(2k)",
        "  <= t(t-1)/2.",
        "```",
        "",
        "最后一步等价于 `t>=k`。解二次不等式得",
        "",
        "```text",
        "g(M) >= (1+sqrt(1+8M))/2.",
        "```",
        "",
        "取最小整数 `k` 使 `C(k,2)>=M`，用 k 个 1 得到反向上界。因此 g(M) 总落在长度小于 1 的区间",
        "",
        "```text",
        "(1+sqrt(1+8M))/2 <= g(M) <= ceil((1+sqrt(1+8M))/2).",
        "```",
        "",
        "## 等号条件",
        "",
        "若下界取等，则整条不等式链取等：`t=k` 为整数、`r=k`、Cauchy 等号迫使全部正坐标相等于 1，且 M=C(k,2)。反之 k 个 1 达到三角数。因此下界取等当且仅当 M 是三角数；忽略排列和补零后等号构造唯一。非三角 M 因极小值达到而严格大于下界。",
        "",
        "## Mixed 候选离下界的距离",
        "",
        "| M | 下界 | 候选成本 | gap | 上侧整数 |",
        "|---:|---:|---:|---:|---:|",
    ]
    for item in examples:
        lines.append(
            f"| {item['score']} | {item['lower_decimal_100']} | {item['candidate_cost_decimal_80']} | {item['candidate_gap']} | {item['upper_integer']} |"
        )
    lines.append("")
    _ws.output_path(here / "BOUND_AUDIT.md").write_text("\n".join(lines), encoding="utf-8")
    failures = [item["score"] for item in examples if not item["inside_interval"]]
    print(
        json.dumps(
            {"mixed_records": len(examples), "interval_failures": failures}, ensure_ascii=False
        )
    )
    if failures:
        raise SystemExit("candidate outside universal interval")


if __name__ == "__main__":
    main()
