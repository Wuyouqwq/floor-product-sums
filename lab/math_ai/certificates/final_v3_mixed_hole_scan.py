#!/usr/bin/env python3
"""Scan final_v3 mixed platforms for candidate exact-score holes."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json


def main() -> None:
    csv_path = "frontier/merged_m100000/final_v3/final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    mixed = []
    holes = []
    for row in rows:
        if "mixed" not in row["kind"]:
            continue
        lo = int(row["range_start"])
        hi = int(row["range_end_observed"])
        score = int(row["candidate_score"])
        record = {
            "range_start": lo,
            "range_end": hi,
            "platform_length": hi - lo + 1,
            "candidate_score": score,
            "candidate_exact_at_top": score == hi,
            "cost_expression": row["cost_expression"],
            "cost_decimal": row["cost_decimal"],
            "kind": row["kind"],
            "construction": json.loads(row["construction_json"]),
            "candidate_hole_scores": list(range(lo, min(score, hi + 1))),
        }
        mixed.append(record)
        if record["candidate_hole_scores"]:
            holes.append(record)
    hole_audit = json.loads(_ws.read_text("verify/mixed_hole_results.json", encoding="utf-8"))
    full_proof = json.loads(
        _ws.read_text("verify/mixed_hole_full_integer_results.json", encoding="utf-8")
    )
    if len(mixed) != 30 or len(holes) != 1 or holes[0]["candidate_hole_scores"] != [58324]:
        raise AssertionError("unexpected final_v3 mixed-platform catalog")
    holes[0]["small_K_spectrum"] = [
        {
            "K": r["replace_b_max"],
            "right_type_count": r["right_local_partition_count"],
            "combination_count": r["combination_count"],
            "exact_58324_count": r["exact_target_count"],
            "maximum_score": r["maximum_score"],
            "nearby_score_counts": {str(x["score"]): x["count"] for x in r["nearby_histogram"]},
        }
        for r in hole_audit["records"]
    ]
    holes[0]["full_fixed_two_class_integer_grid_result"] = {
        "exact_58324_count": full_proof["full_integer_grid_exact_58324_count"],
        "top_spectrum": full_proof["full_integer_grid_top_spectrum"],
        "scope": full_proof["metadata"]["grid"],
    }
    payload = {
        "metadata": {
            "input_csv": str(csv_path),
            "criterion": "a mixed platform is a candidate exact-score hole when range_start < candidate_score",
            "warning": "frontier visibility itself remains conjectural/numerical unless separately proved",
        },
        "summary": {
            "mixed_platform_count": len(mixed),
            "mixed_platforms_length_gt_1": sum(r["platform_length"] > 1 for r in mixed),
            "candidate_exact_score_hole_count": sum(len(r["candidate_hole_scores"]) for r in holes),
            "candidate_hole_scores": [m for r in holes for m in r["candidate_hole_scores"]],
            "first_candidate_hole": min(m for r in holes for m in r["candidate_hole_scores"]),
            "scan_range_max": 100000,
        },
        "hole_platforms": holes,
        "all_mixed_platforms": mixed,
    }
    _ws.output_path("verify/final_v3_mixed_hole_scan.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path("verify/final_v3_mixed_hole_scan.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in mixed)) + "\n", encoding="utf-8"
    )
    lines = [
        "# final_v3 mixed 平台 exact-score 洞扫描",
        "",
        "- M<=100000 的 final_v3 中共有 30 个 mixed 平台；29 个长度为1。",
        "- 唯一长度大于1的平台是 `[58324,58325]`，代表构造得分58325。因此58324是此范围内第一个、也是唯一的 mixed exact-score 洞候选。",
        "- K=12/20/24/30 的局部分拆谱均缺58324；完整固定两平方类正整数网格证明又把全部K<=233封口，顶端谱为58325后跳到至多58323。",
        "- 这仍不是全实域不存在证明，且 final_v3 前沿身份本身属于当前候选前沿。",
        "",
        "逐个平台与小K谱见 JSON/JSONL。",
        "",
    ]
    _ws.output_path("verify/FINAL_V3_MIXED_HOLE_SCAN.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
