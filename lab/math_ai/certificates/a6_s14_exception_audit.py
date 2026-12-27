#!/usr/bin/env python3
"""Exact audit of the two bounded-family S0(14)-1 exceptions."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from decimal import Decimal, localcontext

from math_ai.certificates.a6_extra_tail_radical_search import search


def frontier_row(path: str, score: int) -> dict[str, str]:
    with _ws.open_input(path, "r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if int(row["range_start"]) <= score <= int(row["range_end_observed"]):
                return row
    raise ValueError(f"frontier score not covered: {score}")


def main() -> None:
    records = []
    for s in (13, 14, 15):
        low = search(s, 120)
        high = search(s, 180)
        for key in (
            "parameter_tuple_count",
            "budget_boundary_digest",
            "exact_target_count",
            "overrun_count",
        ):
            if low[key] != high[key]:
                raise AssertionError(f"precision instability {key} at s={s}")
        high["precision_cross_check"] = (
            "120/180-digit budget boundaries and target outcomes identical"
        )
        records.append(high)

    hits = records[1]["exact_target_witnesses"]
    assert [
        (hit["a"], hit["extra_core_count"], hit["tail_numerator_c"], hit["n5"], hit["n2"])
        for hit in hits
    ] == [
        (10, 1, 10, 12, 0),
        (13, 1, 10, 12, 0),
    ]
    assert records[0]["exact_target_count"] == records[2]["exact_target_count"] == 0

    with localcontext() as context:
        context.prec = 180
        root2 = Decimal(2).sqrt()
        root3 = Decimal(3).sqrt()
        root5 = Decimal(5).sqrt()
        root10 = Decimal(10).sqrt()
        root13 = Decimal(13).sqrt()
        a6_cost = 6 * root5 + 14 * root2
        frontier_cost = 19 * root3
        cost10 = 12 * root5 + 2 * root10
        cost13 = 12 * root5 + root13 + Decimal(10) / root13

    frontier_path = "frontier/merged_m100000/final_v3/final_frontier_steps.csv"
    row508 = frontier_row(frontier_path, 508)
    assert row508["cost_expression"] == "57/sqrt(3)"

    exception_records = [
        {
            "parameters": {"a": 10, "r": 1, "c": 10, "n5": 12, "n2": 0},
            "explicit_vector": "(sqrt(5))^12, (sqrt(10))^2",
            "score_breakdown": "5*C(12,2)+10+24*floor(sqrt(50))=330+10+168=508",
            "score": 508,
            "cost_expression": "12*sqrt(5)+2*sqrt(10)",
            "cost_decimal": str(cost10),
            "A6_14_cost_difference_A6_minus_exception": str(a6_cost - cost10),
            "exact_A6_comparison_certificate": "after division by sqrt(2): 3*sqrt(10)+2*sqrt(5)<14; squaring reduces to sqrt(2)<43/30, whose square is 2<1849/900",
            "fixed_graph_KKT": True,
            "KKT_certificate": "separate tight cliques: lambda_5=1/(11*sqrt(5)) on each sqrt(5)-pair and lambda_10=1/sqrt(10) on the unique sqrt(10)-pair; all cross edges are slack",
            "frontier_cost_difference_exception_minus_19sqrt3": str(cost10 - frontier_cost),
            "exact_frontier_comparison_certificate": "cost^2=760+240*sqrt(2)>1083=(19*sqrt(3))^2 because sqrt(2)>323/240",
        },
        {
            "parameters": {"a": 13, "r": 1, "c": 10, "n5": 12, "n2": 0},
            "explicit_vector": "(sqrt(5))^12, sqrt(13), 10/sqrt(13)",
            "score_breakdown": "5*C(12,2)+10+12*floor(sqrt(65))+12*floor(10*sqrt(5/13))=330+10+96+72=508",
            "score": 508,
            "cost_expression": "12*sqrt(5)+23/sqrt(13)",
            "cost_decimal": str(cost13),
            "A6_14_cost_difference_A6_minus_exception": str(a6_cost - cost13),
            "exact_A6_comparison_certificate": "multiply by sqrt(13): 6*sqrt(65)+23<14*sqrt(26); after squaring it suffices that sqrt(65)<2227/276",
            "fixed_graph_KKT": False,
            "KKT_obstruction": "the only tight edge in the two-point third block has product 10; stationarity requires one multiplier lambda with lambda*(10/sqrt(13))=lambda*sqrt(13)=1, impossible since 13!=10; both cross edge classes to sqrt(5) are slack",
            "frontier_cost_difference_exception_minus_19sqrt3": str(cost13 - frontier_cost),
            "exact_frontier_comparison_certificate": "after multiplication by sqrt(13), (12*sqrt(65)+23)^2> (19*sqrt(39))^2 because sqrt(65)>2095/276",
        },
    ]

    payload = {
        "metadata": {
            "bounded_family": "(sqrt(2))^n2,(sqrt(5))^n5,(sqrt(a))^r,c/sqrt(a), a<=50,r<=5,c<=3a,n5<=12",
            "scope": "complete bounded-family target check for s=13,14,15; frontier comparison uses the current final_v3 candidate envelope",
        },
        "A6_s14": {
            "top_score": 509,
            "target": 508,
            "cost_expression": "6*sqrt(5)+14*sqrt(2)",
            "cost_decimal": str(a6_cost),
        },
        "adjacent_s_scan": [
            {
                "s": record["s"],
                "parameter_tuple_count": record["parameter_tuple_count"],
                "top": record["top"],
                "target": record["target"],
                "exact_target_count": record["exact_target_count"],
                "best": record["best"],
                "overrun_count": record["overrun_count"],
                "precision_cross_check": record["precision_cross_check"],
            }
            for record in records
        ],
        "exceptions": exception_records,
        "frontier_at_M508": {
            "range": [int(row508["range_start"]), int(row508["range_end_observed"])],
            "candidate_score": int(row508["candidate_score"]),
            "cost_expression": row508["cost_expression"],
            "cost_decimal": row508["cost_decimal"],
            "conclusion": "both score-508 exceptions are strictly more expensive, so neither changes the current candidate frontier",
        },
        "interpretation": "isolated low-s arithmetic coincidence in this bounded family: no hit at s=13 or 15, and the all-s factor audit found no other hit for s>=3",
    }
    _ws.output_path("verify/a6_s14_exception_audit.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# A6(s=14) 的两个 S0−1 低位例外",
        "",
        "在第三平方类单尾有界族中，`s=14` 有且仅有两个命中 `S0−1=508` 的参数型：",
        "",
        "1. `(sqrt(5))^12,(sqrt(10))^2`，成本 `12sqrt(5)+2sqrt(10)`；固定图 KKT 通过。",
        "2. `(sqrt(5))^12,sqrt(13),10/sqrt(13)`，成本 `12sqrt(5)+23/sqrt(13)`；固定图 KKT 不通过。",
        "",
        "二者都严格便宜于 A6(14) 的 `6sqrt(5)+14sqrt(2)`，所以确实填上了该受限族的缺一层；"
        "但当前 M=508 候选成本是 `57/sqrt(3)=19sqrt(3)`，又严格便宜于二者，故不改变候选前沿。",
        "",
        f"完整相邻检查覆盖 s=13,14,15 共 {sum(int(r['parameter_tuple_count']) for r in records):,} 个预算参数边界，"
        "命中数依次为 0,2,0；120/180位边界摘要一致。结合全部 s 的因子枚举，这两个点是该有界族的孤立低位偶合，不是新渐近族起点。",
        "",
    ]
    _ws.output_path("verify/A6_S14_EXCEPTION_AUDIT.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps({"hits": len(hits), "kkt_pass": 1, "frontier_changes": 0}, ensure_ascii=False))


if __name__ == "__main__":
    main()
