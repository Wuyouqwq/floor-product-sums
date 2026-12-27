#!/usr/bin/env python3
"""Merge all third-round final_v2 exact/multiplicity evidence into one ledger."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from pathlib import Path

FINAL_MIXED = {213, 381, 786, 1893, 4971, 6007, 9901}


def canonical_union(
    base: list[dict[str, object]], new: list[dict[str, object]]
) -> list[dict[str, object]]:
    unique: dict[str, dict[str, object]] = {}
    for item in base:
        canonical = item["canonical"]
        key = json.dumps(canonical, sort_keys=True)
        unique[key] = canonical
    for item in new:
        canonical = {
            "squarefree_denominator": item["squarefree_denominator"],
            "coefficients_over_sqrt_s": item["coefficients_over_sqrt_s"],
        }
        key = json.dumps(canonical, sort_keys=True)
        unique[key] = canonical
    return list(unique.values())


def render(records: list[dict[str, object]]) -> str:
    common = [r for r in records if r["kind"] == "common_denominator"]
    mixed = [r for r in records if r["kind"] == "mixed_radical"]
    multi = [r for r in common if r["multiplicity_lower_bound"] >= 2]
    high_mult = [r for r in common if r["multiplicity_lower_bound"] >= 5]
    split_new = [r for r in common if r["local_split_new_type_count"]]
    lines = [
        "# final_v2（M≤10000）第三轮精确复核总账",
        "",
        f"- 平台总数：**{len(records)}**（公共分母 {len(common)}，混合根号 {len(mixed)}）。",
        f"- 公共分母重数下界至少 2：**{len(multi)}**；最高下界：**{max(r['multiplicity_lower_bound'] for r in common)}**。",
        f"- 公共分母有限搜索 overrun：**{sum(bool(r['overrun_observed']) for r in common)}**。",
        f"- 固定图精确 KKT 未通过：**{sum(not r['fixed_graph_kkt_exact'] for r in records)}**。",
        f"- 局部有理拆分增加类型的平台：**{len(split_new)}**。",
        f"- 增广字母表在单向拆分闭包之外再增加类型的平台：**{sum(bool(r['inverse_merge_extra_beyond_split_closure']) for r in common)}**。",
        "",
        "## 重数下界至少 5",
        "",
        "| M | cost | mult LB | evidence tier | split new | inverse extra |",
        "|---:|---:|---:|---|---:|---:|",
    ]
    for r in high_mult:
        lines.append(
            f"| {r['score']} | {r['cost_expression']} | {r['multiplicity_lower_bound']} | "
            f"{r['evidence_tier']} | {r['local_split_new_type_count']} | {r['inverse_merge_extra_beyond_split_closure']} |"
        )
    lines.extend(
        [
            "",
            "## 局部拆分新增平台",
            "",
            ", ".join(str(r["score"]) for r in split_new) + ".",
            "",
            "## 证据边界",
            "",
            "- 成本≤50 的 170 个公共分母平台：完整枚举基础整数分拆及总分子≤64的等价缩放；再做片段分母≤32、支撑最多增加4的同根号无损拆分闭包。",
            "- 成本>50 的 331 个公共分母平台：先在该分母于 final_v2 出现过的全局整数分子字母表内完整枚举计数向量；对 d=5,6,12 又加入拆分产生的小分子（分别含1或2）重扫，并做同样的局部拆分闭包。这里的最高分与 overrun 只对明确列出的有限字母表负责。",
            "- 7 个混合根号平台：精确得分、代数成本、固定图 KKT、相邻顺序和任意实数一步拆分审计；没有穷举所有本质不同的混合核心。",
            "",
            "逐点规范化构造、成本键、重数、最高观察分、overrun、KKT、下界间隙及证据范围见 JSON/JSONL。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    here = Path("research/verify")
    csv_path = here.parent / "frontier" / "merged_m10000" / "final_v2" / "final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    low = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_lowcost_results.json", encoding="utf-8")
        )["records"]
    }
    low_split = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_lowcost_split_results.json", encoding="utf-8")
        )["records"]
    }
    high = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_alphabet_results.json", encoding="utf-8")
        )["records"]
    }
    high_split = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_split_results.json", encoding="utf-8")
        )["records"]
    }
    augmented = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_augmented_results.json", encoding="utf-8")
        )["records"]
    }
    augmented_split = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_augmented_split_results.json", encoding="utf-8")
        )["records"]
    }
    mixed_all = {
        r["score"]: r
        for r in json.loads(_ws.read_text(here / "multiradical_results.json", encoding="utf-8"))[
            "records"
        ]
    }
    with _ws.open_input(here / "frontier10000_bound_gaps.jsonl", "r", encoding="utf-8") as handle:
        bound = {
            record["score"]: record
            for line in handle
            if line.strip()
            for record in (json.loads(line),)
        }

    records = []
    for row in rows:
        M = int(row["candidate_score"])
        if row["kind"] == "common_denominator":
            if M in low:
                source = low[M]
                split = low_split[M]
                original_split_new = split["new_split_type_count"]
                augmented_new = 0
                evidence_tier = "low_cost_partition_complete_within_scaled_limit"
            elif M in augmented:
                source = augmented[M]
                split = augmented_split[M]
                original_split_new = high_split[M]["new_split_type_count"]
                augmented_new = source["new_type_count_vs_prior"]
                inverse_merge_extra = max(
                    0,
                    source["multiplicity_lower_bound"]
                    - high_split[M]["combined_multiplicity_lower_bound"],
                )
                evidence_tier = "high_cost_augmented_candidate_alphabet"
            else:
                source = high[M]
                split = high_split[M]
                original_split_new = split["new_split_type_count"]
                augmented_new = 0
                inverse_merge_extra = 0
                evidence_tier = "high_cost_global_candidate_alphabet"
            if M in low:
                inverse_merge_extra = 0
            canonical = canonical_union(
                source["canonical_constructions"], split["new_constructions"]
            )
            multiplicity = split["combined_multiplicity_lower_bound"]
            if len(canonical) != multiplicity:
                raise ValueError(
                    f"canonical count mismatch M={M}: {len(canonical)} != {multiplicity}"
                )
            records.append(
                {
                    "score": M,
                    "range_start": int(row["range_start"]),
                    "kind": row["kind"],
                    "cost_expression": row["cost_expression"],
                    "cost_decimal": row["cost_decimal"],
                    "cost_key": source["cost_key"],
                    "denominator": source.get("base_denominator", source.get("denominator")),
                    "total_numerator": source.get("base_total", source.get("total_numerator")),
                    "canonical_constructions": canonical,
                    "multiplicity_lower_bound": multiplicity,
                    "multiplicity_grid": source["multiplicity_lower_bound"],
                    "local_split_new_type_count": original_split_new,
                    "augmented_alphabet_new_type_count": augmented_new,
                    "inverse_merge_extra_beyond_split_closure": inverse_merge_extra,
                    "same_cost_max_score_observed": split["same_cost_max_score"],
                    "overrun_observed": split["overrun"],
                    "fixed_graph_kkt_exact": source.get(
                        "all_fixed_graph_kkt", source.get("all_exact_types_fixed_graph_kkt")
                    )
                    and split["all_new_types_fixed_graph_kkt"],
                    "exact_score_verified": True,
                    "universal_lower_bound": bound[M]["universal_lower_bound"],
                    "gap_above_universal_lower_bound": bound[M]["additive_gap"],
                    "evidence_tier": evidence_tier,
                    "scope": source["evidence_scope"] + "; " + split["evidence_scope"],
                }
            )
        else:
            if M not in FINAL_MIXED:
                raise ValueError(f"unexpected mixed final_v2 point M={M}")
            source = mixed_all[M]
            records.append(
                {
                    "score": M,
                    "range_start": int(row["range_start"]),
                    "kind": row["kind"],
                    "cost_expression": row["cost_expression"],
                    "cost_decimal": row["cost_decimal"],
                    "cost_key": {"algebraic_square_terms": source["cost_square_terms"]},
                    "denominator": None,
                    "total_numerator": None,
                    "canonical_constructions": [{"coordinate_groups": source["coordinate_groups"]}],
                    "multiplicity_lower_bound": source["known_multiplicity_lower_bound"],
                    "multiplicity_grid": None,
                    "local_split_new_type_count": 0,
                    "augmented_alphabet_new_type_count": 0,
                    "inverse_merge_extra_beyond_split_closure": 0,
                    "same_cost_max_score_observed": M,
                    "overrun_observed": False,
                    "fixed_graph_kkt_exact": source["fixed_graph_kkt_exact"],
                    "exact_score_verified": source["score_exact"],
                    "universal_lower_bound": bound[M]["universal_lower_bound"],
                    "gap_above_universal_lower_bound": bound[M]["additive_gap"],
                    "evidence_tier": "mixed_exact_construction_kkt_neighbor_and_one_step_split",
                    "scope": source["scope"],
                }
            )

    if len(records) != 508 or len(low) != 170 or len(high) != 331:
        raise ValueError("unexpected coverage count")
    if any(not r["exact_score_verified"] or not r["fixed_graph_kkt_exact"] for r in records):
        raise ValueError("exact-score or KKT failure")
    payload = {
        "metadata": {
            "input_csv": str(csv_path),
            "platform_count": len(records),
            "low_cost_common_count": len(low),
            "high_cost_common_count": len(high),
            "mixed_count": len(FINAL_MIXED),
            "warning": "multiplicity is always a lower bound; overrun is relative to the explicitly stated finite evidence scope",
        },
        "summary": {
            "platform_count": len(records),
            "common_count": sum(r["kind"] == "common_denominator" for r in records),
            "mixed_count": sum(r["kind"] == "mixed_radical" for r in records),
            "common_multi_count": sum(
                r["kind"] == "common_denominator" and r["multiplicity_lower_bound"] >= 2
                for r in records
            ),
            "maximum_multiplicity_lower_bound": max(r["multiplicity_lower_bound"] for r in records),
            "overrun_observed_count": sum(bool(r["overrun_observed"]) for r in records),
            "kkt_failure_count": sum(not r["fixed_graph_kkt_exact"] for r in records),
            "split_increased_platform_count": sum(
                bool(r["local_split_new_type_count"]) for r in records
            ),
            "augmented_alphabet_increased_platform_count": sum(
                bool(r["augmented_alphabet_new_type_count"]) for r in records
            ),
            "inverse_merge_extra_platform_count": sum(
                bool(r["inverse_merge_extra_beyond_split_closure"]) for r in records
            ),
        },
        "records": records,
    }
    _ws.output_path(here / "frontier10000_master_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(here / "frontier10000_master_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(here / "FRONTIER10000_MASTER.md").write_text(render(records), encoding="utf-8")
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
