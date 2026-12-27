from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from collections import Counter
from pathlib import Path

HERE = _ws.data_dir("verify")
JSON_PATH = HERE / "fixed_n5_complete_step_classification_audit.json"
FULL_PATH = HERE / "fixed_n5_full_enum_1_49_audit.json"
CSV_PATH = HERE / "fixed_n5_platform_multiplicity_census.csv"
MD_PATH = HERE / "FIXED_N5_PLATFORM_MULTIPLICITY_CENSUS.md"


def frac_text(value: list[int]) -> str:
    numerator, denominator = value
    return str(numerator) if denominator == 1 else f"{numerator}/{denominator}"


def main() -> None:
    audit = json.loads(_ws.read_text(JSON_PATH, encoding="utf-8"))
    full = json.loads(_ws.read_text(FULL_PATH, encoding="utf-8"))
    full_rows = {row["M"]: row for row in full["rows"]}
    rows: list[dict[str, object]] = []

    for row in audit["platform_rows"]:
        m = row["M"]
        if "essential_vector_orbits_complete" in row:
            assert m <= 45
            cost_square = full_rows[m]["candidate_cost_square_exact"]
            exact_count = row["exact_score_orbits_complete"]
            essential_count = row["essential_vector_orbits_complete"]
            level = "complete"
            exact_display = str(exact_count)
            essential_display = str(essential_count)
            proof = "full demand-graph enumeration"
        else:
            assert m >= 49
            cost_square = frac_text(row["cost_square"])
            exact_count = row["explicit_exact_orbits"]
            essential_count = row["essential_orbit_lower_bound"]
            level = "lower_bound"
            exact_display = f">={exact_count}"
            essential_display = f">={essential_count}"
            proof = "nine basic KKT supports + explicit exact predecessors"
        rows.append(
            {
                "M": m,
                "platform_with": m + 1,
                "g5_square": cost_square,
                "exact_score_orbits": exact_count,
                "essential_optimal_orbits": essential_count,
                "count_level": level,
                "exact_score_orbits_display": exact_display,
                "essential_optimal_orbits_display": essential_display,
                "proof": proof,
            }
        )

    assert len(rows) == 45
    assert [row["M"] for row in rows] == audit["platforms"]
    complete = [row for row in rows if row["count_level"] == "complete"]
    bounded = [row for row in rows if row["count_level"] == "lower_bound"]
    assert len(complete) == 11 and max(row["M"] for row in complete) == 45
    assert len(bounded) == 34 and min(row["M"] for row in bounded) == 49

    with _ws.output_path(CSV_PATH).open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "M",
                "platform_with",
                "g5_square",
                "exact_score_orbits",
                "essential_optimal_orbits",
                "count_level",
                "proof",
            ],
        )
        writer.writeheader()
        writer.writerows({key: row[key] for key in writer.fieldnames} for row in rows)

    exact_complete_distribution = Counter(int(row["exact_score_orbits"]) for row in complete)
    essential_complete_distribution = Counter(
        int(row["essential_optimal_orbits"]) for row in complete
    )
    lines = [
        "# 固定 n=5：45个平台的最优向量重数证据表",
        "",
        "本表把完整重数与构造性下界严格分开。前11个平台 `M<=45` 来自全需求图枚举，",
        "其轨道数是完整值；其余34个平台从 `M=49` 起已严格证明平台身份，但当前只统计",
        "显式三核心双尾 exact-score 轨道，并加上至少一个右邻 overscore 轨道，因此均写成下界。",
        "不同紧图描述若重建为同一排序向量，只计一个本质向量轨道。",
        "",
        "| M | 同平台右邻 | `g_5(M)^2` | exact-score轨道 | 本质最优轨道 | 证据级别 |",
        "|---:|---:|---:|---:|---:|---|",
    ]
    for row in rows:
        level = "完整" if row["count_level"] == "complete" else "下界"
        lines.append(
            f"| {row['M']} | {row['platform_with']} | `{row['g5_square']}` | "
            f"{row['exact_score_orbits_display']} | "
            f"{row['essential_optimal_orbits_display']} | {level} |"
        )
    lines.extend(
        [
            "",
            "## 已能无条件读出的重数信息",
            "",
            f"- 完整区 exact-score 轨道数分布：`{dict(sorted(exact_complete_distribution.items()))}`；",
            f"- 完整区本质最优轨道数分布：`{dict(sorted(essential_complete_distribution.items()))}`；",
            f"- 最高平台357至少有 `{bounded[-1]['exact_score_orbits']}` 个 exact-score 轨道，",
            f"  连同右邻 overscore 轨道，本质最优轨道至少 `{bounded[-1]['essential_optimal_orbits']}` 个；",
            "- 高位数字不能解释为完整census：九拓扑枚举证明没有更低成本，却未输出并归并",
            "  所有等成本重建向量。要把下界升级为等号，需要给两个精确枚举器增加规范化向量输出。",
            "",
            "数据源：`fixed_n5_complete_step_classification_audit.json` 与",
            "`fixed_n5_full_enum_1_49_audit.json`。机器可读表见",
            "`fixed_n5_platform_multiplicity_census.csv`。",
            "",
        ]
    )
    _ws.output_path(MD_PATH).write_text("\n".join(lines), encoding="utf-8")
    print(
        json.dumps(
            {
                "platforms": len(rows),
                "complete_multiplicity_rows": len(complete),
                "lower_bound_rows": len(bounded),
                "highest_platform": rows[-1]["M"],
                "highest_platform_exact_orbits_lower_bound": bounded[-1]["exact_score_orbits"],
                "highest_platform_essential_orbits_lower_bound": bounded[-1][
                    "essential_optimal_orbits"
                ],
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
