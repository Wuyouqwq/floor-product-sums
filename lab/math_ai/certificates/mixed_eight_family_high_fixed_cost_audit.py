#!/usr/bin/env python3
"""Join the eight mixed template families to their fixed-cost S-1 audits."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from pathlib import Path

HERE = _ws.data_dir("verify")


def h2_even(n: int) -> int:
    return n * (n - 1)


def h2_odd(n: int) -> int:
    return n * n


def main() -> None:
    classifier = json.loads(
        _ws.read_text(
            Path("research/patterns/mixed_template_family_classifier.json"), encoding="utf-8"
        )
    )
    fixed = json.loads(
        _ws.read_text(Path("research/patterns/mixed_fixed_cost_spectra.json"), encoding="utf-8")
    )
    reverse = json.loads(
        _ws.read_text(HERE / "reverse_mixed_high_parameter_fixed_grid_audit.json", encoding="utf-8")
    )
    by_name = {row["family"]: row for row in classifier["families"]}
    fixed_by_name = {row["family"]: row for row in fixed["families"]}
    reverse_by_name = {row["family"]: row for row in reverse["cases"]}
    reverse_fillers = {row["family"]: row for row in reverse["lower_cost_common_fillers"]}

    rows = []
    for family in ("X3", "A5", "X4", "A6", "Y3", "B3", "Y4", "B4"):
        info = by_name[family]
        n = int(info["last_visible"]["parameter"])
        score = int(info["last_visible"]["score"])
        if family in fixed_by_name:
            theorem = fixed_by_name[family]["theorem_inside_grid"]
            assert theorem["range"] == "all integers s>=3"
            assert theorem["unique_maximum"] and not theorem["minus_one_reachable"]
            assert theorem["second_score_gain"] == -2
            fixed_result = "complete two-grid theorem for every integer parameter >=3"
        else:
            theorem = reverse_by_name[family]["conclusion"]
            assert int(reverse_by_name[family]["parameter"]) == n
            assert theorem == {
                "unique_top": True,
                "S_minus_1_reachable": False,
                "S_minus_2_reachable": True,
            }
            fixed_result = "complete two-grid audit at this high visible parameter"

        if family == "X3":
            filler_score = h2_even(n + 5)
            filler = f"d=2 pure block: (sqrt(2))^{n+5}"
            cost_certificate = "5sqrt(2)<17/sqrt(5), since 50<289/5"
        elif family == "A5":
            filler_score = h2_odd(n + 7)
            filler = f"d=2 one-tail: (sqrt(2))^{n+7},1/sqrt(2)"
            cost_certificate = "15/sqrt(2)<5sqrt(5), since 225/2<125"
        elif family == "X4":
            filler_score = (n - 1) ** 2 + 14 * (n - 1) + 50
            filler = f"A5({n-1})"
            cost_certificate = "A5(n-1)<X4(n), since sqrt(2)>3/sqrt(5) (2>9/5)"
        elif family == "A6":
            filler_score = (n + 4) ** 2 + 9 * (n + 4) + 21
            filler = f"natural predecessor X3({n+4})"
            cost_certificate = "X3(n+4)<A6(n), since 13/sqrt(5)>4sqrt(2) (169/5>32)"
        else:
            rf = reverse_fillers[family]
            filler_score = int(rf["score"])
            filler = "d=80 " + ",".join(f"{p}^{count}" for p, count in rf["blocks"])
            cost_certificate = str(rf["strict_lower_cost_certificate"])

        difference = score - filler_score
        if family == "A6":
            assert difference == 2
            global_status = (
                "no S-1 filler found; remains the only candidate-envelope hole mechanism"
            )
        else:
            assert difference == 1
            global_status = "S-1 exactly filled at strictly lower cost"
        rows.append(
            {
                "family": family,
                "visible_count_in_3512": int(info["count"]),
                "audited_high_parameter": n,
                "top_score": score,
                "fixed_cost_two_grid_result": fixed_result,
                "fixed_cost_unique_top": True,
                "fixed_cost_S_minus_1_reachable": False,
                "fixed_cost_S_minus_2_reachable": True,
                "lower_cost_predecessor": filler,
                "predecessor_score": filler_score,
                "score_deficit": difference,
                "cost_certificate": cost_certificate,
                "candidate_envelope_status": global_status,
            }
        )

    assert sum(row["visible_count_in_3512"] for row in rows) == 3512
    assert sum(row["visible_count_in_3512"] for row in rows if row["family"] != "A6") == 3453
    assert sum(row["visible_count_in_3512"] for row in rows if row["score_deficit"] == 1) == 3453

    payload = {
        "metadata": {
            "classified_mixed_platform_count": 3512,
            "classification_coverage": "3512/3512",
            "scope": "one last/high visible parameter per family, plus the all-parameter theorem for X3,A5,X4,A6",
        },
        "families": rows,
        "count_level_conclusion": {
            "non_A6_mixed_states": 3453,
            "non_A6_states_in_families_with_exact_lower_cost_S_minus_1_filler": 3453,
            "A6_states_in_classifier": by_name["A6"]["count"],
            "A6_length_two_platforms_after_low-state correction": 58,
        },
        "interpretation": (
            "All eight audited high states have the same internal fixed-two-grid top hole. "
            "The global distinction is that seven templates possess a strict lower-cost exact S-1 "
            "predecessor; A6's natural predecessor is only S-2."
        ),
    }
    _ws.output_path(HERE / "mixed_eight_family_high_fixed_cost_audit.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = [
        "# 八个 mixed 模板族：高位固定成本谱与缺一填补复核",
        "",
        "3512 个 mixed 平台已被八族 100% 分类。本表对每族取最后一个高位显露参数；",
        "X3/A5/X4/A6 引用并复算适用于全部参数 `>=3` 的固定双网格定理，",
        "Y3/B3/Y4/B4 则对所列高位参数完成全部固定双整数网格的独立精确审计。",
        "",
        "|族|平台数|高位参数|顶分|固定双网格 S-1|更低成本前驱差|全候选解释|",
        "|---|---:|---:|---:|---|---:|---|",
    ]
    for row in rows:
        lines.append(
            f"|{row['family']}|{row['visible_count_in_3512']}|{row['audited_high_parameter']}|"
            f"{row['top_score']}|不可达（且 S-2 可达）|{row['score_deficit']}|"
            f"{row['candidate_envelope_status']}|"
        )
    lines += [
        "",
        "反向四族的完整粗网格审计先把任意左部件 `p>=14` 拆成 `5+(p-5)`，",
        "再对字母 `1..13` 使用模 5 余数罚项的精确差分式。低交叉斜率右分拆由",
        "`r(G-3k)` 项统一排除；顶斜率层只剩有限个近顶记录。四族均为唯一顶分、",
        "无 S-1、有 S-2。JSON 保留了每个右分拆上界及全部 `E>=-30` 记录。",
        "",
        "关键区别不在固定双网格内部，而在更便宜的外部前驱：X3、A5、X4 以及四个",
        "反向族都有精确 S-1 填补；A6 的自然前驱 `X3(n+4)` 只到 S-2。于是 3453 个",
        "非 A6 mixed 状态全部属于“内部缺一、外部已填”的七族，A6 仍是当前候选并集",
        "唯一暴露长度 2 平台的模板机制（分类器计 59 个 A6 状态，低位修正后长度 2 为58个）。",
    ]
    _ws.output_path(HERE / "MIXED_EIGHT_FAMILY_HIGH_FIXED_COST_AUDIT.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["count_level_conclusion"], ensure_ascii=False))


if __name__ == "__main__":
    main()
