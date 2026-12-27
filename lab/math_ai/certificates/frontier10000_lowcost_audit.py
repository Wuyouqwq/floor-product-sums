#!/usr/bin/env python3
"""Full integer-partition audit for common-denominator frontier costs up to a cap."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.exact import score_count_report
from math_ai.certificates.kkt_audit import audit_vector
from math_ai.certificates.scan_scaled_grids import canonical_json, enumerate_grid
from math_ai.certificates.verify_frontier import Plateau, floor_score, vector_key

VERSION = 1


def parse_common(row: dict[str, str]) -> tuple[int, tuple[int, ...]]:
    data = json.loads(row["construction_json"])
    if data["kind"] != "common_denominator":
        raise ValueError("not a common-denominator row")
    return int(data["denominator"]), tuple(int(v) for v in data["parts"])


def audit_common(
    row: dict[str, str], checkpoint_dir_text: str, scaled_total_limit: int
) -> dict[str, object]:
    M = int(row["candidate_score"])
    checkpoint_dir = Path(checkpoint_dir_text)
    checkpoint = checkpoint_dir / f"M{M}.json"
    signature = row["construction_json"]
    if _ws.data_is_file(checkpoint):
        cached = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        if (
            cached.get("version") == VERSION
            and cached.get("signature") == signature
            and cached.get("scaled_total_limit") == scaled_total_limit
        ):
            return cached

    started = time.perf_counter()
    d, representative = parse_common(row)
    L = sum(representative)
    if floor_score(representative, d) != M:
        raise ValueError(f"bad representative score M={M}")
    max_scale = max(1, scaled_total_limit // L)
    unique: dict[tuple[int, tuple[Fraction, ...]], dict[str, object]] = {}
    grids = []
    maximum = M
    for scale in range(1, max_scale + 1):
        p = Plateau(M, M, L, d, row["cost_expression"], representative)
        types, grid_max, leaves, pruned = enumerate_grid(p, scale)
        sd = d * scale * scale
        sL = L * scale
        maximum = max(maximum, grid_max)
        exact = types.get(M, [])
        score_report = score_count_report(
            {score: len(score_types) for score, score_types in types.items()}, M
        )
        grids.append(
            {
                "scale": scale,
                "L": sL,
                "d": sd,
                "maximum_score": grid_max,
                "exact_count": score_report["exact_count"],
                "overrun_count": score_report["above_target_count"],
                "visited_relevant_leaves": leaves,
                "pruned_branches": pruned,
            }
        )
        for q in exact:
            key = vector_key(q, sd)
            if key not in unique:
                unique[key] = {
                    "canonical": canonical_json(key),
                    "source": {"q": list(q), "d": sd, "L": sL, "scale": scale},
                }
    constructions = list(unique.values())
    kkt_records = [
        audit_vector(M, tuple(item["source"]["q"]), int(item["source"]["d"]), "m10000_lowcost")
        for item in constructions
    ]
    cost_sq = Fraction(L * L, d)
    record = {
        "version": VERSION,
        "signature": signature,
        "score": M,
        "range_start": int(row["range_start"]),
        "cost_decimal": row["cost_decimal"],
        "cost_expression": row["cost_expression"],
        "cost_key": {
            "squared_numerator": cost_sq.numerator,
            "squared_denominator": cost_sq.denominator,
        },
        "base_denominator": d,
        "base_total": L,
        "scaled_total_limit": scaled_total_limit,
        "grids": grids,
        "multiplicity_lower_bound": len(constructions),
        "canonical_constructions": constructions,
        "same_cost_max_score": maximum,
        "overrun": maximum > M,
        "all_fixed_graph_kkt": all(r["exact_rational_kkt_certificate"] for r in kkt_records),
        "kkt_records": kkt_records,
        "runtime_seconds": time.perf_counter() - started,
        "evidence_scope": "complete integer partitions in base grid and equivalent scales whose total numerator is within limit",
    }
    _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(checkpoint).write_text(
        json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return record


def render(records: list[dict[str, object]], cap: DecimalLike) -> str:
    multi = [r for r in records if r["multiplicity_lower_bound"] >= 2]
    lines = [
        f"# final_v2 公共分母平台完整分拆（成本≤{cap}）",
        "",
        f"- 已审计平台：**{len(records)}**",
        f"- 网格重数至少 2：**{len(multi)}**",
        f"- 同成本 overrun：**{sum(bool(r['overrun']) for r in records)}**",
        f"- 固定图 KKT 全通过：**{all(r['all_fixed_graph_kkt'] for r in records)}**",
        "",
        "| M | 成本 | 重数下界 | 同成本最高分 | overrun | KKT | 秒 |",
        "|---:|---:|---:|---:|---|---|---:|",
    ]
    for r in records:
        if r["multiplicity_lower_bound"] >= 2 or r["overrun"]:
            lines.append(
                f"| {r['score']} | {r['cost_expression']} | {r['multiplicity_lower_bound']} | "
                f"{r['same_cost_max_score']} | {r['overrun']} | {r['all_fixed_graph_kkt']} | {r['runtime_seconds']:.3f} |"
            )
    lines.extend(
        [
            "",
            "表只展开重数>=2或overrun的点；全量逐点记录见 JSONL。重数是扫描网格并集下界，不是全实域计数。",
            "",
        ]
    )
    return "\n".join(lines)


DecimalLike = str


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument(
        "--csv",
        type=Path,
        default=here.parent
        / "frontier"
        / "merged_m10000"
        / "final_v2"
        / "final_frontier_steps.csv",
    )
    parser.add_argument("--cost-cap", type=float, default=50.0)
    parser.add_argument("--scaled-total-limit", type=int, default=64)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    with _ws.open_input(args.csv, "r", encoding="utf-8", newline="") as handle:
        rows = [
            row
            for row in csv.DictReader(handle)
            if row["kind"] == "common_denominator" and float(row["cost_decimal"]) <= args.cost_cap
        ]
    checkpoint_dir = args.out_dir / "frontier10000_lowcost_parts"
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(audit_common, row, str(checkpoint_dir), args.scaled_total_limit): int(
                row["candidate_score"]
            )
            for row in rows
        }
        for future in as_completed(futures):
            M = futures[future]
            result = future.result()
            records.append(result)
            if result["multiplicity_lower_bound"] >= 2 or result["overrun"]:
                print(
                    f"M={M} mult={result['multiplicity_lower_bound']} max={result['same_cost_max_score']}",
                    flush=True,
                )
    records.sort(key=lambda item: item["score"])
    payload = {
        "metadata": {
            "input_csv": str(args.csv),
            "cost_cap": args.cost_cap,
            "scaled_total_limit": args.scaled_total_limit,
            "platform_count": len(records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir / "frontier10000_lowcost_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "frontier10000_lowcost_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "FRONTIER10000_LOWCOST.md").write_text(
        render(records, str(args.cost_cap)), encoding="utf-8"
    )
    failures = [r["score"] for r in records if r["overrun"] or not r["all_fixed_graph_kkt"]]
    print(
        json.dumps(
            {
                "records": len(records),
                "multi": sum(r["multiplicity_lower_bound"] >= 2 for r in records),
                "failures": failures,
            },
            ensure_ascii=False,
        )
    )
    if failures:
        raise SystemExit("low-cost frontier audit failure")


if __name__ == "__main__":
    main()
