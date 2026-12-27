#!/usr/bin/env python3
"""Search lower-support same-cost replacements for the five mixed outliers.

The search is exact in the stated two-square-class integer grid.  The sqrt(5)
side is completely partitioned; the sqrt(2) side is completely enumerated
subject to a numerator cap.  This is evidence about support rigidity, not an
all-real proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import json
import subprocess
import time
from pathlib import Path

POINTS = (
    # M, L5, L2, observed support, universal support lower bound
    (786, 22, 44, 27, 16),
    (1893, 17, 78, 43, 26),
    (4971, 17, 132, 70, 42),
    (6007, 17, 146, 77, 46),
    (9901, 17, 190, 99, 58),
)


def run(
    executable: Path, M: int, L5: int, L2: int, lo: int, hi: int, cap: int
) -> dict[str, object]:
    started = time.perf_counter()
    proc = subprocess.run(
        [str(executable), str(M), str(L5), str(L2), str(lo), str(hi), str(cap)],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(proc.stdout)
    result["runtime_seconds"] = time.perf_counter() - started
    result["scope"] = (
        f"complete over all integer partitions q of {L5} on the sqrt(5) side and all "
        f"integer partitions r of {L2} on the sqrt(2) side with parts <= {cap}, "
        f"for total support {lo}..{hi}; no claim for larger numerators, fractional grids, "
        "other algebraic coordinate classes, or arbitrary reals"
    )
    return result


def main() -> None:
    executable = build_source(
        _ws.source_path("verify/mixed_support_grid.cpp"), extra_flags=("-march=native",)
    )
    records = []
    for M, L5, L2, observed, lower in POINTS:
        # Broad depth with small numerators, plus a wider-alphabet audit of the
        # immediately smaller support where a counterexample is most likely.
        broad = run(executable, M, L5, L2, lower, observed - 1, 6)
        adjacent = run(executable, M, L5, L2, observed - 1, observed - 1, 8)
        merged_by_support = {r["support"]: r for r in broad["support_records"]}
        merged_by_support[observed - 1] = adjacent["support_records"][0]
        supports = [merged_by_support[n] for n in sorted(merged_by_support)]
        feasible = [r for r in supports if r["feasible_count"]]
        record = {
            "score": M,
            "cost_square_class_numerators": {"sqrt5_grid_sum": L5, "sqrt2_grid_sum": L2},
            "observed_support": observed,
            "universal_support_lower_bound": lower,
            "broad_max_sqrt2_numerator": 6,
            "adjacent_support_max_sqrt2_numerator": 8,
            "sqrt5_partition_count": broad["sqrt5_partition_count"],
            "support_records": supports,
            "lower_support_feasible_found": bool(feasible),
            "feasible_supports": [r["support"] for r in feasible],
            "nearest_adjacent_support_gap": adjacent["support_records"][0]["gap_to_target"],
            "broad_scope": broad["scope"],
            "adjacent_scope": adjacent["scope"],
            "runtime_seconds": broad["runtime_seconds"] + adjacent["runtime_seconds"],
        }
        records.append(record)
        print(
            f"M={M} lower-support feasible={record['lower_support_feasible_found']} "
            f"adjacent gap={record['nearest_adjacent_support_gap']} runtime={record['runtime_seconds']:.3f}s",
            flush=True,
        )
    payload = {
        "metadata": {
            "arithmetic": "exact integer floors, including floor(q*r/sqrt(10)) by integer square comparison",
            "interpretation": "negative result supports only grid-local support rigidity",
        },
        "summary": {
            "point_count": len(records),
            "points_with_lower_support_feasible": sum(
                r["lower_support_feasible_found"] for r in records
            ),
            "adjacent_support_gaps": {
                str(r["score"]): r["nearest_adjacent_support_gap"] for r in records
            },
        },
        "records": records,
    }
    _ws.output_path("verify/mixed_support_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path("verify/mixed_support_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    lines = [
        "# mixed 平台同成本小支撑搜索",
        "",
        "固定两个平方类的精确成本：`sum(q)/sqrt(5) + sum(r)/sqrt(2)`。sqrt(5) 侧枚举全部整数分拆；sqrt(2) 侧在全部较低支撑上穷举分子1..6，并在紧邻支撑上扩到1..8。",
        "",
        "| M | observed n | universal LB | adjacent best-M | lower-support feasible |",
        "|---:|---:|---:|---:|---|",
    ]
    for r in records:
        lines.append(
            f"| {r['score']} | {r['observed_support']} | {r['universal_support_lower_bound']} | "
            f"{r['nearest_adjacent_support_gap']} | {r['lower_support_feasible_found']} |"
        )
    lines.extend(
        [
            "",
            "若全部为 False，这只支持以下局部猜想：在上述两平方类整数网格和给定分子上界内，候选支撑数是最小的。它不排除更大分子、细分有理网格、其他代数平方类或一般实数替代。逐支撑最高分与最大化构造见 JSON。",
            "",
        ]
    )
    _ws.output_path("verify/MIXED_SUPPORT.md").write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps(payload["summary"], ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
