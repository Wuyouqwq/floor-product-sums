#!/usr/bin/env python3
"""Join exact tail multiplicities to the narrow final_v3 cost transitions."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path


def main() -> None:
    getcontext().prec = 140
    here = Path("research/verify")
    frontier_dir = here.parent / "frontier" / "merged_m100000" / "final_v3"
    tail = json.loads(
        _ws.read_text(here / "final_v3_tail_signature_results.json", encoding="utf-8")
    )
    multiplicity = {
        int(row["score"]): int(row["uniform_signature_multiplicity_lower_bound"])
        for row in tail["platforms"]
    }

    steps: dict[int, dict[str, object]] = {}
    with _ws.open_input(
        frontier_dir / "final_frontier_steps.csv", "r", encoding="utf-8", newline=""
    ) as handle:
        for row in csv.DictReader(handle):
            score = int(row["candidate_score"])
            construction = json.loads(row["construction_json"])
            steps[score] = {"kind": row["kind"], "construction": construction}

    joined = []
    with _ws.open_input(
        frontier_dir / "stats" / "narrowest_adjacent_cost_gaps.csv",
        "r",
        encoding="utf-8",
        newline="",
    ) as handle:
        for row in csv.DictReader(handle):
            previous_score = int(row["previous_range_end"])
            current_score = int(row["current_range_end"])
            previous_mult = multiplicity.get(previous_score)
            current_mult = multiplicity.get(current_score)
            if max(previous_mult or 0, current_mult or 0) < 5:
                continue
            record: dict[str, object] = {
                "cost_gap": row["gap"],
                "previous_score": previous_score,
                "previous_range_start": int(row["previous_range_start"]),
                "previous_multiplicity": previous_mult,
                "previous_expression": row["previous_expression"],
                "current_score": current_score,
                "current_range_start": int(row["current_range_start"]),
                "current_multiplicity": current_mult,
                "current_expression": row["current_expression"],
            }
            previous = steps[previous_score]
            current = steps[current_score]
            if previous["kind"] == current["kind"] == "common_denominator":
                p = previous["construction"]
                c = current["construction"]
                old_square = Fraction(sum(p["parts"]) ** 2, int(p["denominator"]))
                new_square = Fraction(sum(c["parts"]) ** 2, int(c["denominator"]))
                difference = new_square - old_square
                if difference <= 0:
                    raise AssertionError("adjacent common costs not increasing")
                record["exact_squared_cost_difference"] = {
                    "numerator": difference.numerator,
                    "denominator": difference.denominator,
                    "text": str(difference),
                }
            else:
                record["exact_squared_cost_difference"] = None
            joined.append(record)

    joined.sort(key=lambda item: Decimal(str(item["cost_gap"])))
    payload = {
        "metadata": {
            "scope": "adjacent final_v3 transitions having a common-denominator endpoint with uniform tail multiplicity at least five",
            "warning": "multiplicity is conditional on the candidate frontier; mixed endpoints have no tail-signature multiplicity entry",
        },
        "summary": {
            "transition_count": len(joined),
            "sub_0_01_gap_count": sum(
                Decimal(str(r["cost_gap"])) < Decimal("0.01") for r in joined
            ),
            "sub_0_0011_gap_count": sum(
                Decimal(str(r["cost_gap"])) < Decimal("0.0011") for r in joined
            ),
            "narrowest": joined[0],
        },
        "transitions": joined,
    }
    output = here / "final_v3_multiplicity_gap_results.json"
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = [
        "# final_v3 高重数—窄成本间隔联表",
        "",
        f"至少一个公共分母端点具有统一尾签名重数 `>=5` 的相邻转移共有 **{len(joined)}** 个；其中成本差 `<0.01` 的有 **{payload['summary']['sub_0_01_gap_count']}** 个。",
        "",
        "最窄的 12 个：",
        "",
        "| gap | previous M (mult) | current M (mult) | exact difference of squared costs |",
        "|---:|---:|---:|---:|",
    ]
    for row in joined[:12]:
        exact = row["exact_squared_cost_difference"]
        exact_text = "mixed endpoint" if exact is None else exact["text"]
        lines.append(
            f"| {Decimal(str(row['cost_gap'])):.12g} | {row['previous_score']} ({row['previous_multiplicity'] or '-'}) | "
            f"{row['current_score']} ({row['current_multiplicity'] or '-'}) | {exact_text} |"
        )
    lines.extend(
        [
            "",
            "尤其 `48897 -> 48930` 是六重到五重平台之间的新高敏感近碰撞；两端均为公共分母型，平方成本差在 JSON 中以既约有理数保存。普通双精度只适合发现，最终排序仍应使用代数比较。",
            "",
        ]
    )
    _ws.output_path(here / "FINAL_V3_MULTIPLICITY_GAPS.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
