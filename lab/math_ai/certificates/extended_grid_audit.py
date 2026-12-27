#!/usr/bin/env python3
"""Exact same-cost grid multiplicity/KKT audit for selected M>100 candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.kkt_audit import audit_vector
from math_ai.certificates.scan_scaled_grids import canonical_json, enumerate_grid
from math_ai.certificates.verify_frontier import Plateau, floor_score, vector_key

DEFAULT_TARGETS = (
    137,
    157,
    211,
    212,
    216,
    261,
    277,
    308,
    331,
    381,
    443,
    466,
    469,
    533,
    534,
    601,
    631,
    632,
    704,
)
CHECKPOINT_VERSION = 1


def parse_witnesses(text: str) -> list[tuple[int, tuple[int, ...]]]:
    output = []
    for item in text.split(";"):
        d_text, q_text = item.split(":", 1)
        d = int(d_text.removeprefix("d="))
        q = tuple(int(v) for v in q_text.split(",") if v)
        output.append((d, q))
    return output


def load_rows(csv_path: Path, targets: set[int]) -> list[dict[str, str]]:
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if int(row["step_score"]) in targets]
    found = {int(row["step_score"]) for row in rows}
    missing = targets - found
    if missing:
        raise ValueError(f"missing target scores in CSV: {sorted(missing)}")
    return rows


def audit_row(
    row: dict[str, str], checkpoint_dir_text: str, scaled_total_limit: int
) -> dict[str, object]:
    M = int(row["step_score"])
    checkpoint_dir = Path(checkpoint_dir_text)
    checkpoint = checkpoint_dir / f"M{M}.json"
    if _ws.data_is_file(checkpoint):
        cached = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        if (
            cached.get("checkpoint_version") == CHECKPOINT_VERSION
            and cached.get("input_witnesses") == row["witnesses"]
            and cached.get("scaled_total_limit") == scaled_total_limit
        ):
            return cached

    if M == 381:
        record = {
            "checkpoint_version": CHECKPOINT_VERSION,
            "score": M,
            "status": "superseded_common_denominator_grid",
            "input_witnesses": row["witnesses"],
            "old_cost_key": row["cost_squared"],
            "replacement": "15sqrt(2)+17sqrt(5)/5; see multiradical_results.jsonl",
            "scaled_total_limit": scaled_total_limit,
            "scope": "old grid skipped because a strictly lower exact polished construction is known",
        }
        _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
        _ws.output_path(checkpoint).write_text(
            json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        return record

    started = time.perf_counter()
    witness_specs = parse_witnesses(row["witnesses"])
    cost_sq = Fraction(row["cost_squared"])
    validations = []
    grid_seeds: dict[tuple[int, int], tuple[int, ...]] = {}
    for d, q in witness_specs:
        L = sum(q)
        actual_score = floor_score(q, d)
        actual_cost_sq = Fraction(L * L, d)
        validations.append(
            {
                "d": d,
                "q": list(q),
                "score": actual_score,
                "cost_square": str(actual_cost_sq),
                "valid": actual_score == M and actual_cost_sq == cost_sq,
            }
        )
        if actual_score != M or actual_cost_sq != cost_sq:
            raise ValueError(f"invalid CSV witness at M={M}: d={d}, q={q}")
        grid_seeds.setdefault((L, d), q)

    unique: dict[tuple[int, tuple[Fraction, ...]], dict[str, object]] = {}
    grids = []
    overall_max = M
    for (base_L, base_d), representative in sorted(grid_seeds.items()):
        max_scale = max(1, scaled_total_limit // base_L)
        for scale in range(1, max_scale + 1):
            p = Plateau(M, M, base_L, base_d, row["cost"], representative)
            types, maximum, leaves, pruned = enumerate_grid(p, scale)
            L = base_L * scale
            d = base_d * scale * scale
            overall_max = max(overall_max, maximum)
            exact = types.get(M, [])
            grids.append(
                {
                    "base_L": base_L,
                    "base_d": base_d,
                    "scale": scale,
                    "L": L,
                    "d": d,
                    "maximum_score": maximum,
                    "exact_score_partition_count": len(exact),
                    "score_above_target_partition_count": sum(
                        len(v) for score, v in types.items() if score > M
                    ),
                    "visited_relevant_leaves": leaves,
                    "pruned_branches": pruned,
                }
            )
            for q in exact:
                key = vector_key(q, d)
                if key not in unique:
                    unique[key] = {
                        "canonical": canonical_json(key),
                        "source": {"q": list(q), "d": d, "L": L, "scale": scale},
                    }

    constructions = list(unique.values())
    kkt_records = []
    for item in constructions:
        source = item["source"]
        kkt_records.append(audit_vector(M, tuple(source["q"]), int(source["d"]), "extended_grid"))

    record = {
        "checkpoint_version": CHECKPOINT_VERSION,
        "score": M,
        "range_start": int(row["range_start"]),
        "status": "audited",
        "cost_key": {
            "squared_numerator": cost_sq.numerator,
            "squared_denominator": cost_sq.denominator,
        },
        "cost_decimal_input": row["cost"],
        "input_witness_count": len(witness_specs),
        "input_witnesses": row["witnesses"],
        "input_validations": validations,
        "scaled_total_limit": scaled_total_limit,
        "grids": grids,
        "maximum_score_across_scanned_grids": overall_max,
        "multiplicity_grid": len(constructions),
        "canonical_constructions": constructions,
        "all_exact_fixed_graph_kkt": all(r["exact_rational_kkt_certificate"] for r in kkt_records),
        "kkt_records": kkt_records,
        "runtime_seconds": time.perf_counter() - started,
        "scope": "complete listed common-denominator grids and affordable equivalent scalings; not all real vectors",
    }
    _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(checkpoint).write_text(
        json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return record


def render_markdown(records: list[dict[str, object]]) -> str:
    lines = [
        "# M>100 定向同成本网格多重性复核",
        "",
        "| M | 状态 | 网格重数 | 扫描最高分 | 固定图 KKT | 秒 |",
        "|---:|---|---:|---:|---|---:|",
    ]
    for r in sorted(records, key=lambda item: item["score"]):
        if r["status"] != "audited":
            lines.append(f"| {r['score']} | {r['status']} | - | - | - | - |")
        else:
            lines.append(
                f"| {r['score']} | audited | {r['multiplicity_grid']} | "
                f"{r['maximum_score_across_scanned_grids']} | {r['all_exact_fixed_graph_kkt']} | {r['runtime_seconds']:.3f} |"
            )
    lines.extend(
        [
            "",
            "计数是已列公共分母网格及预算允许的等成本缩放网格并集，经等价分母规范化去重；不是全实域重数。",
            "M=381 的旧公共分母网格已被更低的多根号抛光构造支配，故不再花费资源枚举旧成本。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument(
        "--csv", type=Path, default=here.parent / "results" / "exploratory_frontier.csv"
    )
    parser.add_argument("--scores", type=int, nargs="+", default=DEFAULT_TARGETS)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--scaled-total-limit", type=int, default=110)
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    rows = load_rows(args.csv, set(args.scores))
    checkpoint_dir = args.out_dir / "extended_parts"
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(audit_row, row, str(checkpoint_dir), args.scaled_total_limit): int(
                row["step_score"]
            )
            for row in rows
        }
        for future in as_completed(futures):
            M = futures[future]
            record = future.result()
            records.append(record)
            print(f"M={M} status={record['status']}", flush=True)

    records.sort(key=lambda item: item["score"])
    payload = {
        "metadata": {
            "input_csv": str(args.csv),
            "targets": list(args.scores),
            "workers": args.workers,
            "scaled_total_limit": args.scaled_total_limit,
            "warning": "finite common-denominator grid audit only",
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "extended_grid_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "extended_grid_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "EXTENDED_GRID_RESULTS.md").write_text(
        render_markdown(records), encoding="utf-8"
    )
    failures = [
        r["score"]
        for r in records
        if r["status"] == "audited"
        and (
            r["maximum_score_across_scanned_grids"] != r["score"]
            or not r["all_exact_fixed_graph_kkt"]
        )
    ]
    print(json.dumps({"records": len(records), "failures": failures}, ensure_ascii=False))
    if failures:
        raise SystemExit("extended grid audit failure")


if __name__ == "__main__":
    main()
