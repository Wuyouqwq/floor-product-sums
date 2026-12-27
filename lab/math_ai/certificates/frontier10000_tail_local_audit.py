#!/usr/bin/env python3
"""Full-small-letter inverse-merge audit in explicit core-shift windows.

For each high-cost common-denominator candidate whose historical alphabet was
not already ``1..max(parts)``, enumerate constructions with the same numerator
sum consisting of ``n`` copies of the maximum numerator ``p`` and an arbitrary
partition using every letter ``1,...,p-1``.  The range ``floor(L/p)-n <= K`` is
exhaustive.  It is deliberately not advertised as a proof outside that window.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import csv
import json
import subprocess
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction

from math_ai.certificates.frontier10000_alphabet_audit import compressed_kkt
from math_ai.certificates.scan_scaled_grids import canonical_json
from math_ai.certificates.verify_frontier import floor_score, vector_key

SHIFT_WINDOWS = {6: 8, 12: 8, 36: 5, 80: 4}
PRIORITY_SCORES = {
    216,
    308,
    469,
    534,
    632,
    912,
    1092,
    1729,
    2088,
    2356,
    3258,
    3744,
    5267,
    5499,
    6579,
    7401,
    7751,
    7756,
    8037,
    9333,
    9641,
}


def parse_common(row: dict[str, str]) -> tuple[int, tuple[int, ...]]:
    data = json.loads(row["construction_json"])
    return int(data["denominator"]), tuple(int(v) for v in data["parts"])


def canonical_key(canonical: dict[str, object]) -> str:
    return json.dumps(canonical, sort_keys=True, separators=(",", ":"))


def witness_record(raw: dict[str, object], d: int, p: int) -> dict[str, object]:
    core_count = int(raw["core_count"])
    tail = tuple(int(v) for v in raw["tail"])
    q = (p,) * core_count + tail
    counts = Counter(q)
    values = tuple(sorted(counts, reverse=True))
    multiplicities = tuple(counts[v] for v in values)
    return {
        "core_count": core_count,
        "core_shift": None,
        "tail": list(tail),
        "counts_by_numerator": {str(v): counts[v] for v in values},
        "integer_partition": list(q),
        "denominator": d,
        "canonical": canonical_json(vector_key(q, d)),
        "support": len(q),
        "score_exact": floor_score(q, d),
        "kkt": compressed_kkt(values, multiplicities, d),
    }


def run_one(executable: str, row: dict[str, str], shift: int) -> dict[str, object]:
    started = time.perf_counter()
    M = int(row["candidate_score"])
    d, representative = parse_common(row)
    p = max(representative)
    L = sum(representative)
    proc = subprocess.run(
        [executable, str(M), str(d), str(p), str(L), str(shift)],
        check=True,
        capture_output=True,
        text=True,
    )
    raw = json.loads(proc.stdout)
    exact = [witness_record(item, d, p) for item in raw["exact"]]
    maximizers = [witness_record(item, d, p) for item in raw["maximizers"]]
    n0 = L // p
    for item in exact + maximizers:
        item["core_shift"] = n0 - item["core_count"]
    if not any(item["score_exact"] == M for item in exact):
        raise ValueError(f"candidate absent from core window M={M}")
    if any(item["score_exact"] != M for item in exact):
        raise ValueError(f"bad exact witness M={M}")
    return {
        "score": M,
        "range_start": int(row["range_start"]),
        "cost_expression": row["cost_expression"],
        "cost_decimal": row["cost_decimal"],
        "cost_key": {
            "squared_numerator": Fraction(L * L, d).numerator,
            "squared_denominator": Fraction(L * L, d).denominator,
        },
        "denominator": d,
        "total_numerator": L,
        "core_numerator": p,
        "full_tail_alphabet": list(range(1, p)),
        "max_core_shift": shift,
        "minimum_core_count": max(0, n0 - shift),
        "maximum_tail_sum": L - max(0, n0 - shift) * p,
        "enumerated_partitions": int(raw["enumerated_partitions"]),
        "window_exact_type_count": len(exact),
        "canonical_constructions": exact,
        "same_cost_window_max_score": int(raw["same_cost_window_max_score"]),
        "maximizers": maximizers,
        "overrun": int(raw["same_cost_window_max_score"]) > M,
        "all_exact_types_fixed_graph_kkt": all(
            item["kkt"]["exact_symmetric_kkt_certificate"] for item in exact
        ),
        "runtime_seconds": time.perf_counter() - started,
        "evidence_scope": (
            f"complete over numerator alphabet 1..{p} subject to at least "
            f"{max(0, n0-shift)} copies of core numerator {p} "
            f"(core shift <= {shift}); unrestricted outside this window"
        ),
    }


def render(payload: dict[str, object]) -> str:
    records = payload["records"]
    changed = [r for r in records if r["new_type_count_vs_master"] or r["overrun"]]
    priority = [r for r in records if r["score"] in PRIORITY_SCORES]
    lines = [
        "# final_v2 全小字母逆向合并审计",
        "",
        f"- 新扫描平台：**{len(records)}**；相对第三轮总账新增类型的平台：**{sum(bool(r['new_type_count_vs_master']) for r in records)}**。",
        f"- 新规范化类型：**{sum(r['new_type_count_vs_master'] for r in records)}**；窗口内 overrun：**{sum(bool(r['overrun']) for r in records)}**。",
        f"- 精确类型固定图 KKT 未通过：**{sum(not r['all_exact_types_fixed_graph_kkt'] for r in records)}**。",
        "- d=1,2,3,5 的既有扫描已经使用完整 `1..max` 字母表；本轮补齐 d=6,12,36,80 的缺失小字母，并对每点声明 core-shift 完备窗口。",
        "",
        "## 新类型或 overrun",
        "",
        "| M | d | K | prior mult | window mult | new | max score | overrun |",
        "|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in changed:
        lines.append(
            f"| {r['score']} | {r['denominator']} | {r['max_core_shift']} | "
            f"{r['master_multiplicity_lower_bound']} | {r['window_exact_type_count']} | "
            f"{r['new_type_count_vs_master']} | {r['same_cost_window_max_score']} | {r['overrun']} |"
        )
    lines.extend(
        [
            "",
            "## 当前 5/6 重与近碰撞重点",
            "",
            "| M | d | K | union mult LB | max score | new |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for r in priority:
        lines.append(
            f"| {r['score']} | {r['denominator']} | {r['max_core_shift']} | "
            f"{r['union_multiplicity_lower_bound']} | {r['same_cost_window_max_score']} | "
            f"{r['new_type_count_vs_master']} |"
        )
    lines.extend(
        [
            "",
            "每条记录的 `evidence_scope` 给出窗口边界；因此这里的 overrun=0 不是全分拆或全实域结论。规范化构造与精确 KKT 证书见 JSON/JSONL。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    executable = build_source(
        _ws.source_path("verify/tail_local_exact.cpp"), extra_flags=("-march=native",)
    )
    csv_path = "frontier/merged_m10000/final_v2/final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        all_rows = list(csv.DictReader(handle))
    selected: list[tuple[dict[str, str], int]] = []
    for row in all_rows:
        if row["kind"] != "common_denominator" or float(row["cost_decimal"]) <= 50:
            continue
        d, _ = parse_common(row)
        if d in SHIFT_WINDOWS:
            selected.append((row, SHIFT_WINDOWS[d]))
    selected.sort(
        key=lambda item: (
            int(item[0]["candidate_score"]) not in PRIORITY_SCORES,
            int(item[0]["candidate_score"]),
        )
    )

    master_data = json.loads(
        _ws.read_text("verify/frontier10000_master_results.json", encoding="utf-8")
    )
    master = {int(r["score"]): r for r in master_data["records"]}
    records: list[dict[str, object]] = []
    workers = min(8, len(selected))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(run_one, str(executable), row, shift): int(row["candidate_score"])
            for row, shift in selected
        }
        for index, future in enumerate(as_completed(futures), 1):
            record = future.result()
            prior = master[record["score"]]
            prior_keys = {canonical_key(c) for c in prior["canonical_constructions"]}
            window_keys = {
                canonical_key(item["canonical"]): item for item in record["canonical_constructions"]
            }
            new_keys = sorted(set(window_keys) - prior_keys)
            union_keys = prior_keys | set(window_keys)
            record.update(
                {
                    "master_multiplicity_lower_bound": prior["multiplicity_lower_bound"],
                    "new_type_count_vs_master": len(new_keys),
                    "new_constructions_vs_master": [window_keys[key] for key in new_keys],
                    "union_multiplicity_lower_bound": len(union_keys),
                }
            )
            records.append(record)
            if (
                record["score"] in PRIORITY_SCORES
                or record["new_type_count_vs_master"]
                or record["overrun"]
            ):
                print(
                    f"[{index}/{len(selected)}] M={record['score']} d={record['denominator']} "
                    f"window={record['window_exact_type_count']} new={record['new_type_count_vs_master']} "
                    f"max={record['same_cost_window_max_score']} leaves={record['enumerated_partitions']}",
                    flush=True,
                )
    records.sort(key=lambda item: item["score"])
    payload = {
        "metadata": {
            "input_csv": str(csv_path),
            "full_alphabet_rule": "all integer numerators 1..max numerator in the representative",
            "shift_windows_by_denominator": {str(k): v for k, v in SHIFT_WINDOWS.items()},
            "already_full_denominators": [1, 2, 3, 5],
            "warning": "complete only inside each explicitly stated core-shift window",
        },
        "summary": {
            "record_count": len(records),
            "new_platform_count": sum(bool(r["new_type_count_vs_master"]) for r in records),
            "new_type_count": sum(r["new_type_count_vs_master"] for r in records),
            "overrun_count": sum(bool(r["overrun"]) for r in records),
            "kkt_failure_count": sum(not r["all_exact_types_fixed_graph_kkt"] for r in records),
            "enumerated_partition_count": sum(r["enumerated_partitions"] for r in records),
        },
        "records": records,
    }
    _ws.output_path("verify/frontier10000_tail_local_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path("verify/frontier10000_tail_local_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path("verify/FRONTIER10000_TAIL_LOCAL.md").write_text(
        render(payload), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False), flush=True)
    if payload["summary"]["overrun_count"] or payload["summary"]["kkt_failure_count"]:
        raise SystemExit("tail-local audit found an overrun or KKT failure")


if __name__ == "__main__":
    main()
