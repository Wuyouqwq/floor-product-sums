#!/usr/bin/env python3
"""Local zero-loss rational split closure for high-cost alphabet witnesses."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.frontier10000_alphabet_audit import compressed_kkt
from math_ai.certificates.split_closure import canonical, closure, score


def parse_canonical(item: dict[str, object]) -> tuple[int, tuple[Fraction, ...]]:
    data = item["canonical"]
    return int(data["squarefree_denominator"]), canonical(
        tuple(Fraction(v) for v in data["coefficients_over_sqrt_s"])
    )


def lcm(values: list[int]) -> int:
    result = 1
    for value in values:
        result = math.lcm(result, value)
    return result


def vector_record(s: int, coeffs: tuple[Fraction, ...]) -> dict[str, object]:
    scale = lcm([v.denominator for v in coeffs])
    q = tuple(int(v * scale) for v in coeffs)
    d = s * scale * scale
    counts = Counter(q)
    values = tuple(sorted(counts, reverse=True))
    multiplicities = tuple(counts[v] for v in values)
    return {
        "squarefree_denominator": s,
        "coefficients_over_sqrt_s": [str(v) for v in coeffs],
        "support": len(coeffs),
        "score": score(coeffs, s),
        "integer_grid_realization": {"q": list(q), "d": d},
        "kkt": compressed_kkt(values, multiplicities, d),
    }


def render(records: list[dict[str, object]], max_denominator: int, support_extra: int) -> str:
    increased = [r for r in records if r["new_split_type_count"]]
    truncated = [r for r in records if r["truncated"]]
    failed = [r for r in records if not r["all_new_types_fixed_graph_kkt"]]
    lines = [
        "# final_v2 公共分母平台局部无损拆分闭包",
        "",
        f"- 平台：**{len(records)}**",
        f"- 拆分闭包增加重数的平台：**{len(increased)}**",
        f"- 截断平台：**{len(truncated)}**",
        f"- 新类型固定图 KKT 未通过平台：**{len(failed)}**",
        f"- 片段约分分母上限：`{max_denominator}`；相对初始最大支撑数最多增加 `{support_extra}`。",
        "",
        "| M | alphabet seeds | split closure | new | combined mult LB | truncated | KKT |",
        "|---:|---:|---:|---:|---:|---|---|",
    ]
    for r in records:
        if r["new_split_type_count"] or r["truncated"] or not r["all_new_types_fixed_graph_kkt"]:
            lines.append(
                f"| {r['score']} | {r['alphabet_seed_count']} | {r['split_closure_count']} | "
                f"{r['new_split_type_count']} | {r['combined_multiplicity_lower_bound']} | "
                f"{r['truncated']} | {r['all_new_types_fixed_graph_kkt']} |"
            )
    lines.extend(
        [
            "",
            "> 这是同一平方自由根号类内的局部有理拆分；不覆盖跨根号或一般无理变换。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument(
        "--alphabet-results", type=Path, default=here / "frontier10000_alphabet_results.json"
    )
    parser.add_argument("--max-denominator", type=int, default=16)
    parser.add_argument("--support-extra", type=int, default=2)
    parser.add_argument("--max-states", type=int, default=5000)
    parser.add_argument("--result-stem", default="frontier10000_split")
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    source = json.loads(_ws.read_text(args.alphabet_results, encoding="utf-8"))
    records = []
    for index, item in enumerate(source["records"], 1):
        started = time.perf_counter()
        grouped: dict[int, set[tuple[Fraction, ...]]] = {}
        for construction in item["canonical_constructions"]:
            s, coeffs = parse_canonical(construction)
            grouped.setdefault(s, set()).add(coeffs)
        if len(grouped) != 1:
            raise ValueError(f"unexpected radical grouping at M={item['score']}")
        s, seeds = next(iter(grouped.items()))
        max_support = max(map(len, seeds)) + args.support_extra
        found, truncated = closure(seeds, s, args.max_denominator, max_support, args.max_states)
        new = found - seeds
        new_records = [vector_record(s, v) for v in sorted(new, reverse=True)]
        if any(r["score"] != item["score"] for r in new_records):
            raise ValueError(f"score changed at M={item['score']}")
        record = {
            "score": item["score"],
            "cost_key": item["cost_key"],
            "cost_expression": item["cost_expression"],
            "alphabet_seed_count": len(seeds),
            "split_closure_count": len(found),
            "new_split_type_count": len(new),
            "combined_multiplicity_lower_bound": len(found),
            "same_cost_max_score": item.get(
                "same_cost_alphabet_max_score", item.get("same_cost_max_score")
            ),
            "overrun": item["overrun"],
            "max_piece_denominator": args.max_denominator,
            "max_support": max_support,
            "truncated": truncated,
            "all_new_types_fixed_graph_kkt": all(
                r["kkt"]["exact_symmetric_kkt_certificate"] for r in new_records
            ),
            "new_constructions": new_records,
            "runtime_seconds": time.perf_counter() - started,
            "evidence_scope": (
                "candidate-alphabet seeds plus same-squarefree-radical rational zero-loss split closure "
                "within explicit denominator/support/state bounds"
            ),
        }
        records.append(record)
        if record["new_split_type_count"] or record["truncated"]:
            print(
                f"[{index}/{len(source['records'])}] M={item['score']} "
                f"new={record['new_split_type_count']} truncated={truncated}",
                flush=True,
            )

    payload = {
        "metadata": {
            "source": str(args.alphabet_results),
            "max_piece_denominator": args.max_denominator,
            "support_extra": args.support_extra,
            "max_states_per_platform": args.max_states,
            "warning": "local same-radical split closure only",
        },
        "summary": {
            "record_count": len(records),
            "increased_platform_count": sum(bool(r["new_split_type_count"]) for r in records),
            "new_type_count": sum(r["new_split_type_count"] for r in records),
            "truncated_count": sum(bool(r["truncated"]) for r in records),
            "kkt_failure_count": sum(not r["all_new_types_fixed_graph_kkt"] for r in records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / f"{args.result_stem}_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / f"{args.result_stem}_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / f"{args.result_stem.upper()}.md").write_text(
        render(records, args.max_denominator, args.support_extra), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))
    if payload["summary"]["truncated_count"] or payload["summary"]["kkt_failure_count"]:
        raise SystemExit("split audit truncated or found KKT failure")


if __name__ == "__main__":
    main()
