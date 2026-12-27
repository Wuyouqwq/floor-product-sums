#!/usr/bin/env python3
"""Exact squared-cost ordering and universal-bound gaps for final_v2."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

PRIORITY_PAIRS = [(469, 477), (1036, 1056), (1926, 1936), (7751, 7756)]


def parse_common(row: dict[str, str]) -> tuple[int, int]:
    data = json.loads(row["construction_json"])
    if data["kind"] != "common_denominator":
        raise ValueError("not common")
    d = int(data["denominator"])
    L = sum(int(v) for v in data["parts"])
    return L, d


def common_pair_record(left: dict[str, str], right: dict[str, str]) -> dict[str, object]:
    L1, d1 = parse_common(left)
    L2, d2 = parse_common(right)
    sq1 = Fraction(L1 * L1, d1)
    sq2 = Fraction(L2 * L2, d2)
    gap = sq2 - sq1
    getcontext().prec = 100
    c1 = Decimal(L1) / Decimal(d1).sqrt()
    c2 = Decimal(L2) / Decimal(d2).sqrt()
    return {
        "left_score": int(left["candidate_score"]),
        "right_score": int(right["candidate_score"]),
        "left_cost": {"L": L1, "d": d1, "expression": left["cost_expression"]},
        "right_cost": {"L": L2, "d": d2, "expression": right["cost_expression"]},
        "left_cost_square": {"numerator": sq1.numerator, "denominator": sq1.denominator},
        "right_cost_square": {"numerator": sq2.numerator, "denominator": sq2.denominator},
        "squared_gap": {"numerator": gap.numerator, "denominator": gap.denominator},
        "raw_cross_product_residual": L2 * L2 * d1 - L1 * L1 * d2,
        "raw_cross_product_denominator": d1 * d2,
        "cost_gap_decimal": str(c2 - c1),
        "strictly_increasing_exact": gap > 0,
        "scope": "exact comparison because both neighboring costs are common-denominator radicals",
    }


def bound_record(row: dict[str, str]) -> dict[str, object]:
    getcontext().prec = 100
    M = int(row["candidate_score"])
    candidate = Decimal(row["cost_decimal"])
    lower = (Decimal(1) + Decimal(1 + 8 * M).sqrt()) / Decimal(2)
    gap = candidate - lower
    return {
        "score": M,
        "kind": row["kind"],
        "candidate_cost": str(candidate),
        "universal_lower_bound": str(lower),
        "additive_gap": str(gap),
        "relative_gap": str(gap / lower),
        "triangular_equality": math.isqrt(8 * M + 1) ** 2 == 8 * M + 1,
    }


def render(
    pairs: list[dict[str, object]],
    priority: list[dict[str, object]],
    bounds: list[dict[str, object]],
) -> str:
    smallest = sorted(
        pairs,
        key=lambda r: Fraction(r["squared_gap"]["numerator"], r["squared_gap"]["denominator"]),
    )[:15]
    tight_bounds = sorted(bounds, key=lambda r: Decimal(r["additive_gap"]))[:15]
    tight_nontriangular = sorted(
        (r for r in bounds if not r["triangular_equality"]),
        key=lambda r: Decimal(r["additive_gap"]),
    )[:15]
    lines = [
        "# final_v2 相邻成本与通用下界间隙",
        "",
        f"- 连续且均为公共分母型的相邻对：**{len(pairs)}**；精确严格递增：**{sum(r['strictly_increasing_exact'] for r in pairs)}**。",
        f"- 全部 508 个平台相对 `L(M)=(1+sqrt(1+8M))/2` 的高精度间隙已写入 JSONL。",
        "",
        "## 指定身份敏感相邻对",
        "",
        "| M_left → M_right | 平方差 | 未约分交叉残差 | cost gap (100-digit arithmetic) |",
        "|---|---:|---:|---:|",
    ]
    for r in priority:
        g = r["squared_gap"]
        lines.append(
            f"| {r['left_score']} → {r['right_score']} | {g['numerator']}/{g['denominator']} | "
            f"{r['raw_cross_product_residual']} | {r['cost_gap_decimal']} |"
        )
    lines.extend(
        [
            "",
            "## 最小的公共分母相邻平方差（前 15）",
            "",
            "| pair | squared gap | cost gap |",
            "|---|---:|---:|",
        ]
    )
    for r in smallest:
        g = r["squared_gap"]
        lines.append(
            f"| {r['left_score']} → {r['right_score']} | {g['numerator']}/{g['denominator']} | {r['cost_gap_decimal']} |"
        )
    lines.extend(
        [
            "",
            "## 最贴近通用下界的平台（前 15）",
            "",
            "| M | kind | candidate - lower bound | relative gap | triangular equality |",
            "|---:|---|---:|---:|---|",
        ]
    )
    for r in tight_bounds:
        lines.append(
            f"| {r['score']} | {r['kind']} | {r['additive_gap']} | {r['relative_gap']} | {r['triangular_equality']} |"
        )
    lines.extend(
        [
            "",
            "## 非三角数中最贴近通用下界的平台（前 15）",
            "",
            "| M | kind | candidate - lower bound | relative gap |",
            "|---:|---|---:|---:|",
        ]
    )
    for r in tight_nontriangular:
        lines.append(f"| {r['score']} | {r['kind']} | {r['additive_gap']} | {r['relative_gap']} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument(
        "--csv",
        type=Path,
        default=here.parent
        / "frontier"
        / "merged_m10000"
        / "final_v2"
        / "final_frontier_steps.csv",
    )
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()
    with _ws.open_input(args.csv, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    pairs = [
        common_pair_record(a, b)
        for a, b in zip(rows, rows[1:])
        if a["kind"] == b["kind"] == "common_denominator"
    ]
    by_scores = {(r["left_score"], r["right_score"]): r for r in pairs}
    priority = [by_scores[pair] for pair in PRIORITY_PAIRS]
    bounds = [bound_record(row) for row in rows]
    payload = {
        "metadata": {
            "input_csv": str(args.csv),
            "method": "exact rational comparison of squared costs for common/common neighbors; Decimal(100) for displayed cost and lower-bound gaps",
        },
        "summary": {
            "platform_count": len(rows),
            "exact_common_neighbor_pair_count": len(pairs),
            "strict_pair_count": sum(r["strictly_increasing_exact"] for r in pairs),
            "priority_pair_count": len(priority),
        },
        "priority_pairs": priority,
        "common_neighbor_pairs": pairs,
        "bound_gaps": bounds,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "frontier10000_adjacency_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "frontier10000_adjacency_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in pairs)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "frontier10000_bound_gaps.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in bounds)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "FRONTIER10000_ADJACENCY.md").write_text(
        render(pairs, priority, bounds), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))
    if len(priority) != len(PRIORITY_PAIRS) or not all(
        r["strictly_increasing_exact"] for r in pairs
    ):
        raise SystemExit("adjacency audit failure")


if __name__ == "__main__":
    main()
