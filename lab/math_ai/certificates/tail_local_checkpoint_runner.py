#!/usr/bin/env python3
"""Recoverable full-small-alphabet audit, checkpointed one core shift at a time."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import argparse
import csv
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from math_ai.certificates._checkpoint import load_json_checkpoint, write_json_checkpoint
from math_ai.certificates.frontier10000_tail_local_audit import (
    canonical_key,
    parse_common,
    witness_record,
)


def partition_count_bounded(total: int, maximum_part: int) -> int:
    ways = [0] * (total + 1)
    ways[0] = 1
    for part in range(1, maximum_part + 1):
        for value in range(part, total + 1):
            ways[value] += ways[value - part]
    return ways[total]


def run_shift(
    executable: str,
    checkpoint_dir: str,
    M: int,
    d: int,
    p: int,
    L: int,
    K: int,
    shift: int,
) -> tuple[int, dict[str, object]]:
    path = Path(checkpoint_dir) / f"shift_{shift:04d}.json"
    cached = load_json_checkpoint(path)
    if isinstance(cached, dict) and (
        cached.get("score") == M
        and cached.get("enumerated_shift_start") == shift
        and cached.get("enumerated_shift_end") == shift
    ):
        return shift, cached
    proc = subprocess.run(
        [executable, str(M), str(d), str(p), str(L), str(K), str(shift), str(shift)],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(proc.stdout)
    write_json_checkpoint(path, result)
    return shift, result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--score", type=int, default=9640)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    executable = build_source(
        _ws.source_path("verify/tail_local_exact.cpp"), extra_flags=("-march=native",)
    )
    csv_path = "frontier/merged_m10000/final_v2/final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        row = next(r for r in csv.DictReader(handle) if int(r["candidate_score"]) == args.score)
    if row["kind"] != "common_denominator":
        raise ValueError("checkpoint runner currently expects a common-denominator point")
    M = args.score
    d, representative = parse_common(row)
    p = max(representative)
    L = sum(representative)
    K = L // p
    checkpoint_dir = Path("verify/frontier10000_full_small_parts") / f"M{M}"
    _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)

    chunks: dict[int, dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                run_shift,
                str(executable),
                str(checkpoint_dir),
                M,
                d,
                p,
                L,
                K,
                shift,
            ): shift
            for shift in range(K + 1)
        }
        for index, future in enumerate(as_completed(futures), 1):
            shift, result = future.result()
            chunks[shift] = result
            if index % 10 == 0 or result["exact"] or result["same_cost_window_max_score"] > M:
                print(
                    f"[{index}/{K+1}] shift={shift} leaves={result['enumerated_partitions']} "
                    f"exact={len(result['exact'])} max={result['same_cost_window_max_score']}",
                    flush=True,
                )
    if set(chunks) != set(range(K + 1)):
        raise AssertionError("missing shift checkpoint")
    total_leaves = sum(int(r["enumerated_partitions"]) for r in chunks.values())
    expected_leaves = partition_count_bounded(L, p)
    if total_leaves != expected_leaves:
        raise AssertionError(f"partition-count mismatch {total_leaves} != {expected_leaves}")
    raw_exact = [item for shift in range(K + 1) for item in chunks[shift]["exact"]]
    exact = [witness_record(item, d, p) for item in raw_exact]
    maximum = max(int(r["same_cost_window_max_score"]) for r in chunks.values())
    raw_maximizers = [
        item
        for shift in range(K + 1)
        if int(chunks[shift]["same_cost_window_max_score"]) == maximum
        for item in chunks[shift]["maximizers"]
    ][:20]
    maximizers = [witness_record(item, d, p) for item in raw_maximizers]
    master_data = json.loads(
        _ws.read_text("verify/frontier10000_master_results.json", encoding="utf-8")
    )
    master = next(r for r in master_data["records"] if int(r["score"]) == M)
    prior_keys = {canonical_key(c) for c in master["canonical_constructions"]}
    exact_by_key = {canonical_key(item["canonical"]): item for item in exact}
    new_keys = sorted(set(exact_by_key) - prior_keys)
    record = {
        "score": M,
        "cost_expression": row["cost_expression"],
        "denominator": d,
        "total_numerator": L,
        "full_alphabet": list(range(1, p + 1)),
        "enumerated_partition_count": total_leaves,
        "expected_partition_count": expected_leaves,
        "checkpoint_count": K + 1,
        "checkpoint_directory": str(checkpoint_dir),
        "multiplicity_full_alphabet": len(exact),
        "canonical_constructions": exact,
        "same_cost_full_alphabet_max_score": maximum,
        "maximizers": maximizers,
        "overrun": maximum > M,
        "all_exact_types_fixed_graph_kkt": all(
            item["kkt"]["exact_symmetric_kkt_certificate"] for item in exact
        ),
        "master_multiplicity_lower_bound": master["multiplicity_lower_bound"],
        "new_type_count_vs_master": len(new_keys),
        "new_constructions_vs_master": [exact_by_key[key] for key in new_keys],
        "scope": f"complete count-vector enumeration over the full integer numerator alphabet 1..{p}",
    }
    output = Path("verify") / f"frontier10000_full_small_M{M}.json"
    _ws.output_path(output).write_text(
        json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "score": M,
                "leaves": total_leaves,
                "multiplicity": len(exact),
                "maximum": maximum,
                "overrun": record["overrun"],
                "new_vs_master": len(new_keys),
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    if record["overrun"] or not record["all_exact_types_fixed_graph_kkt"]:
        raise SystemExit("full-small-alphabet audit failure")


if __name__ == "__main__":
    main()
