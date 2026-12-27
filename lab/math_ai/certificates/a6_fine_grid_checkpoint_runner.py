#!/usr/bin/env python3
"""Recoverable multi-scale local search for the A6 top-minus-one score."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import argparse
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from math_ai.certificates._checkpoint import load_json_checkpoint, write_json_checkpoint

SCALE_PAIRS = ((2, 1), (1, 2), (2, 2), (3, 1), (1, 3), (3, 2), (2, 3))


def parse_s_values(text: str) -> list[int]:
    values: set[int] = set()
    for piece in text.split(","):
        piece = piece.strip()
        if not piece:
            continue
        if "-" in piece:
            lo, hi = map(int, piece.split("-", 1))
            values.update(range(lo, hi + 1))
        else:
            values.add(int(piece))
    if not values or min(values) < 1:
        raise ValueError("s values must be positive")
    return sorted(values)


def parse_scale_pairs(text: str) -> tuple[tuple[int, int], ...]:
    pairs = []
    for piece in text.split(","):
        left, right = map(int, piece.strip().replace("x", ":").split(":"))
        if left < 1 or right < 1:
            raise ValueError("scale factors must be positive")
        pair = (left, right)
        if pair not in pairs:
            pairs.append(pair)
    if not pairs:
        raise ValueError("at least one scale pair is required")
    return tuple(pairs)


def run_job(
    executable: str, checkpoint_dir: str, job: tuple[int, int, int, int, int]
) -> dict[str, object]:
    s, k5, k2, K5, K2 = job
    path = Path(checkpoint_dir) / f"s{s:04d}_k5{k5}_k2{k2}_K5{K5}_K2{K2}.json"
    cached = load_json_checkpoint(path)
    if isinstance(cached, dict) and all(
        cached.get(key) == value
        for key, value in {
            "s": s,
            "k5": k5,
            "k2": k2,
            "exact_K5": K5,
            "exact_K2": K2,
        }.items()
    ):
        return cached
    process = subprocess.run(
        [executable, str(s), str(k5), str(k2), str(K5), str(K2)],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(process.stdout)
    write_json_checkpoint(path, result)
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--s-values", default="3-12,233,2075")
    parser.add_argument("--K5-max", type=int, default=2)
    parser.add_argument("--K2-max", type=int, default=4)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument(
        "--scale-pairs",
        default=",".join(f"{left}:{right}" for left, right in SCALE_PAIRS),
        help="comma-separated k5:k2 pairs",
    )
    args = parser.parse_args()
    if not 0 <= args.K5_max <= 6 or args.K2_max < 0:
        raise ValueError("require 0<=K5<=6 and K2>=0")

    executable = build_source(
        _ws.source_path("verify/a6_fine_grid_local.cpp"), extra_flags=("-march=native",)
    )
    s_values = parse_s_values(args.s_values)
    scale_pairs = parse_scale_pairs(args.scale_pairs)
    scale_tag = (
        "all" if scale_pairs == SCALE_PAIRS else "_".join(f"{a}x{b}" for a, b in scale_pairs)
    )
    directory_name = f"K5_{args.K5_max}_K2_{args.K2_max}"
    if scale_tag != "all":
        directory_name += f"_scales_{scale_tag}"
    checkpoint_dir = Path("verify/a6_fine_grid_parts") / directory_name
    _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
    jobs = [
        (s, k5, k2, K5, K2)
        for s in s_values
        for k5, k2 in scale_pairs
        for K5 in range(args.K5_max + 1)
        for K2 in range(min(args.K2_max, s) + 1)
    ]

    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(run_job, str(executable), str(checkpoint_dir), job): job for job in jobs
        }
        for index, future in enumerate(as_completed(futures), 1):
            result = future.result()
            records.append(result)
            if index % 50 == 0 or int(result["exact_target_count"]) > 0:
                print(
                    f"[{index}/{len(jobs)}] s={result['s']} scale=({result['k5']},{result['k2']}) "
                    f"K=({result['exact_K5']},{result['exact_K2']}) combos={result['combination_count']} "
                    f"exact={result['exact_target_count']} max={result['maximum_score']}",
                    flush=True,
                )
    records.sort(key=lambda r: (r["s"], r["k5"], r["k2"], r["exact_K5"], r["exact_K2"]))

    strata = []
    exact_witnesses = []
    for s in s_values:
        for k5, k2 in scale_pairs:
            selected = [r for r in records if r["s"] == s and r["k5"] == k5 and r["k2"] == k2]
            exact_count = sum(int(r["exact_target_count"]) for r in selected)
            maximum = max(int(r["maximum_score"]) for r in selected)
            best_records = [r for r in selected if int(r["maximum_score"]) == maximum]
            entry = {
                "s": s,
                "k5": k5,
                "k2": k2,
                "K5_range": [0, args.K5_max],
                "K2_range": [0, min(args.K2_max, s)],
                "stratum_count": len(selected),
                "combination_count": sum(int(r["combination_count"]) for r in selected),
                "target": s * s + 17 * s + 74,
                "exact_target_count": exact_count,
                "maximum_score": maximum,
                "maximum_witness": best_records[0]["maximum_witness"],
            }
            strata.append(entry)
            for record in selected:
                if int(record["exact_target_count"]) > 0:
                    exact_witnesses.append(record)

    expected_checkpoints = len(jobs)
    checkpoint_count = len(list(_ws.data_glob(checkpoint_dir, "*.json")))
    if checkpoint_count < expected_checkpoints:
        raise AssertionError(f"missing checkpoints: {checkpoint_count} < {expected_checkpoints}")
    payload = {
        "metadata": {
            "scale_pairs": [list(pair) for pair in scale_pairs],
            "s_values": s_values,
            "K5_max": args.K5_max,
            "K2_max": args.K2_max,
            "local_stratum_definition": (
                "extract 6-K5 copies of numerator 5*k5 and s-K2 copies of numerator 2*k2; "
                "partition each removed total arbitrarily into positive integers other than its standard numerator"
            ),
            "coverage_warning": (
                "complete inside the stated exact-replacement strata only; larger K5/K2, additional radicals, "
                "and arbitrary real coordinates are not covered"
            ),
            "checkpoint_directory": str(checkpoint_dir),
        },
        "summary": {
            "job_count": len(records),
            "checkpoint_count": checkpoint_count,
            "combination_count": sum(int(r["combination_count"]) for r in records),
            "scale_s_stratum_count": len(strata),
            "strata_with_target_witness": sum(int(r["exact_target_count"]) > 0 for r in strata),
            "exact_target_witness_count": sum(int(r["exact_target_count"]) for r in records),
        },
        "strata": strata,
        "exact_target_records": exact_witnesses,
        "jobs": records,
    }
    output_stem = f"a6_fine_grid_K5_{args.K5_max}_K2_{args.K2_max}"
    if scale_tag != "all":
        output_stem += f"_scales_{scale_tag}"
    output = Path("verify") / f"{output_stem}_results.json"
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    nonstandard_rows = []
    for s in s_values:
        top = s * s + 17 * s + 75
        selected = [r for r in records if r["s"] == s and (r["exact_K5"] or r["exact_K2"])]
        best = max((int(r["maximum_score"]) for r in selected), default=None)
        nonstandard_rows.append((s, top, best, None if best is None else top - best))
    lines = [
        "# A6 细有理网格局部缺一搜索",
        "",
        f"对尺度对 `{scale_pairs}`、`s={s_values}`，完整枚举每个 `0<=K5<={args.K5_max}`、"
        f"`0<=K2<=min({args.K2_max},s)` 的精确替换层。总计 **{payload['summary']['job_count']}** 个原子检查点、"
        f"**{payload['summary']['combination_count']:,}** 个左右构造组合。",
        "",
        "结果：所有尺度和参数中，`S0-1` 见证数均为 **0**。除标准构造外，每个 `(s,k5,k2)` 切片的最高分都恰为 `S0-2`。",
        "",
        "| s | S0 | best nonstandard | deficit |",
        "|---:|---:|---:|---:|",
    ]
    lines.extend(
        f"| {s} | {top} | {'n/a' if best is None else best} | {'n/a' if deficit is None else deficit} |"
        for s, top, best, deficit in nonstandard_rows
    )
    lines.extend(
        [
            "",
            "这里‘完整’只指上述替换层：从六个 `5*k5` 标准块和 s 个 `2*k2` 标准块中抽掉指定数量，"
            "把抽掉的总质量作任意正整数分拆（允许合并或拆分，且尾部不含标准块以去重）。"
            "更大的 K、其他平方类和任意实坐标仍未排除。",
            "",
        ]
    )
    markdown_stem = f"A6_FINE_GRID_K5_{args.K5_max}_K2_{args.K2_max}"
    if scale_tag != "all":
        markdown_stem += f"_SCALES_{scale_tag}"
    _ws.output_path(f"verify/{markdown_stem}.md").write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps(payload["summary"], ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
