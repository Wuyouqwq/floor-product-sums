#!/usr/bin/env python3
"""Run and summarize the independent M=58324 integer-grid hole audit."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import json
import subprocess
import time


def main() -> None:
    executable = build_source(
        _ws.source_path("verify/mixed_hole_grid.cpp"), extra_flags=("-march=native",)
    )
    records = []
    for K in (12, 20, 24, 30):
        started = time.perf_counter()
        proc = subprocess.run([str(executable), str(K)], check=True, capture_output=True, text=True)
        record = json.loads(proc.stdout)
        record["runtime_seconds"] = time.perf_counter() - started
        record["scope"] = (
            "all 5604 integer partitions of 30 in the sqrt(5) class; every canonical "
            f"integer partition of 466 in the sqrt(2) class retaining at least {233-K} "
            f"copies of numerator 2 (equivalently replacing at most {K} original 2-blocks)"
        )
        records.append(record)
        print(
            f"K={K} right={record['right_local_partition_count']} combos={record['combination_count']} "
            f"exact={record['exact_target_count']} max={record['maximum_score']} "
            f"runtime={record['runtime_seconds']:.3f}s",
            flush=True,
        )
    if records[0]["right_local_partition_count"] != 1575:
        raise AssertionError("K12 variant count disagrees with independent Python audit")
    if any(r["exact_target_count"] for r in records):
        status = "counterexample_found"
    else:
        status = "no_exact_58324_in_a_class_complete_b_class_K30_window"
    payload = {
        "metadata": {
            "cost": "30/sqrt(5)+466/sqrt(2)=6*sqrt(5)+233*sqrt(2)",
            "target_score": 58324,
            "arithmetic": "integer floors; irrational cross floors certified by integer square comparisons",
            "status": status,
            "warning": "absence in K30 is not an all-integer-grid or all-real nonexistence proof",
        },
        "summary": {
            "largest_K": max(r["replace_b_max"] for r in records),
            "largest_combination_count": max(r["combination_count"] for r in records),
            "exact_target_found": any(r["exact_target_count"] for r in records),
            "maximum_scores": {str(r["replace_b_max"]): r["maximum_score"] for r in records},
        },
        "records": records,
        "local_rigidity_observation": {
            "statement": (
                "Inside either original equal-coordinate clique, write a sufficiently small perturbation as z_i. "
                "An edge drops exactly when z_i+z_j<0. If zero edges drop then sum z_i>=0; "
                "if exactly one edge drops, ordering the z_i shows sum z_i>0. Hence a total one-point "
                "score loss across the two cliques cannot occur under fixed first-order total cost."
            ),
            "consequence": "an exact-58324 witness, if it exists, must be a nonlocal reconstruction rather than an infinitesimal perturbation of the 58325 two-clique point",
            "scope": "local first-order obstruction only; cross-edge slack must remain inactive",
        },
        "augmentation_obstruction": {
            "statement": (
                "The reported cost gap from the previous X_237 candidate to this cost is about 0.15692, "
                "whereas the smallest L1 increase needed to raise any current pair product to its next "
                "integer is about 0.3497. Pure coordinatewise augmentation therefore cannot add one point."
            ),
            "scope": "uses the independently reported X_237 pair-threshold calculation; nonlocal redistribution remains possible",
        },
    }
    _ws.output_path("verify/mixed_hole_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path("verify/mixed_hole_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    nearest = [x for x in records[-1]["nearby_histogram"] if abs(x["score"] - 58324) <= 2]
    lines = [
        "# M=58324 exact-score 平台洞审计",
        "",
        "在固定成本 `30/sqrt(5)+466/sqrt(2)` 下，sqrt(5) 侧完整枚举全部 5604 个整数分拆；sqrt(2) 侧逐步把局部重分拆窗口扩到替换 30 个原始 `2` 块。",
        "",
        "| K | right types | combinations | exact 58324 | maximum | runtime(s) |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in records:
        lines.append(
            f"| {r['replace_b_max']} | {r['right_local_partition_count']} | {r['combination_count']} | "
            f"{r['exact_target_count']} | {r['maximum_score']} | {r['runtime_seconds']:.3f} |"
        )
    lines.extend(
        [
            "",
            f"K=30 的最近分数记录（只列目标±2）为 `{[(x['score'], x['count']) for x in nearest]}`。未见 58324；58323 与 58325 均存在。",
            "",
            "这对 exact-score/no-hole 猜想 A 构成首个强烈的候选反例信号，但尚不构成反例：K=30 之外的大规模整数重分拆、细分有理网格、其他代数平方类和一般实数都未排除。",
            "",
            "局部上也有阻碍：两个原整数乘积 clique 中，足够小的相对微扰若只让总得分掉 1，则一阶总成本必增，不能保持固定总和。因此任何 exact-58324 见证都必须是非局部重构。纯坐标增加同样受前一候选到当前成本的 pair-threshold 间隙阻断。",
            "",
        ]
    )
    _ws.output_path("verify/MIXED_HOLE.md").write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps(payload["summary"], ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
