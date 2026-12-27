#!/usr/bin/env python3
"""Independent integrity and low-range regression audit for fixed-n=4 candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
import re
from pathlib import Path


def g3_cost(m: int) -> float:
    if m <= 0:
        return 0.0
    if m == 1:
        return 2.0
    if m == 2:
        return 2.0 * math.sqrt(2.0)
    q, r = divmod(m, 3)
    if r == 0:
        return 3.0 * math.sqrt(q)
    if r == 1:
        return (3 * q + 2) / math.sqrt(q + 1)
    return (3 * q + 1) / math.sqrt(q)


def decode(description: str, advertised_score: int) -> tuple[float, int]:
    if description == "support3_exact":
        return g3_cost(advertised_score), advertised_score
    if match := re.fullmatch(r"common:d=(\d+):q=(\d+),(\d+),(\d+),(\d+)", description):
        d, *q = map(int, match.groups())
        score = sum(q[i] * q[j] // d for i in range(4) for j in range(i + 1, 4))
        return sum(q) / math.sqrt(d), score
    if match := re.fullmatch(r"mixed_2x2:a=(\d+):b=(\d+)", description):
        a, b = map(int, match.groups())
        return 2 * math.sqrt(a) + 2 * math.sqrt(b), a + b + 4 * math.isqrt(a * b)
    if match := re.fullmatch(r"same_2x2:a=(\d+):c=(\d+)", description):
        a, c = map(int, match.groups())
        return 2 * (a + c) / math.sqrt(a), a + 4 * c + c * c // a
    if match := re.fullmatch(r"same_3x1:a=(\d+):c=(\d+)", description):
        a, c = map(int, match.groups())
        return (3 * a + c) / math.sqrt(a), 3 * (a + c)
    if match := re.fullmatch(r"formula_r(0|2|3|6):q=(\d+)", description):
        residue, q = map(int, match.groups())
        if residue == 0:
            return 4 * math.sqrt(q), 6 * q
        if residue == 2:
            return 2 * math.sqrt(4 * q + 2), 6 * q + 2
        if residue == 3:
            return (4 * q + 3) / math.sqrt(q + 1), 6 * q + 3
        return 4 * math.sqrt(q + 1), 6 * q + 6
    raise ValueError(f"unknown construction: {description}")


def load_full_graph(results: Path) -> dict[int, dict[str, object]]:
    rows: dict[int, dict[str, object]] = {}
    for name in ("fixed_n4_scan_30.json", "fixed_n4_scan_31_42.json"):
        data = json.loads(_ws.read_text(results / name, encoding="utf-8"))
        for row in data["rows"]:
            rows[int(row["M"])] = {
                "best_cost": float(row["best_cost"]),
                "evidence": "completed full JSON with minimizer records",
                "source": name,
            }
    checkpoint = results / "fixed_n4_scan_43_52_terminal_checkpoint.json"
    if _ws.data_exists(checkpoint):
        data = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        for row in data["rows"]:
            rows[int(row["M"])] = {
                "best_cost": float(row["best_cost"]),
                "evidence": "captured terminal summary only; minimizer graph not preserved",
                "source": checkpoint.name,
            }
    return rows


def main() -> None:
    results = _ws.data_dir("results")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=results / "fixed_n4_fast_candidates_10000.csv",
    )
    args = parser.parse_args()
    with _ws.open_input(args.input, "r", encoding="utf-8", newline="") as handle:
        raw = list(csv.DictReader(handle))

    rows = []
    integrity_errors = []
    previous_cost = -math.inf
    for expected_m, row in enumerate(raw, 1):
        m = int(row["M"])
        cost = float(row["cost"])
        advertised_score = int(row["construction_score"])
        reconstructed_cost, reconstructed_score = decode(row["construction"], advertised_score)
        record = {
            "M": m,
            "cost": cost,
            "construction": row["construction"],
            "construction_score": advertised_score,
            "reconstructed_cost": reconstructed_cost,
            "reconstructed_score": reconstructed_score,
        }
        if m != expected_m:
            integrity_errors.append({"M": m, "error": f"row index {expected_m}"})
        if advertised_score < m or reconstructed_score != advertised_score:
            integrity_errors.append(
                {"M": m, "error": "construction score mismatch or below threshold"}
            )
        if abs(cost - reconstructed_cost) > 2e-12 * max(1.0, cost):
            integrity_errors.append({"M": m, "error": "construction cost mismatch"})
        if cost + 2e-12 < previous_cost:
            integrity_errors.append({"M": m, "error": "threshold costs decrease"})
        previous_cost = cost
        rows.append(record)

    full = load_full_graph(results)
    regression = []
    mismatches = []
    for m in sorted(full):
        if m == 0:
            continue
        candidate = rows[m - 1]
        delta = candidate["cost"] - float(full[m]["best_cost"])
        item = {
            "M": m,
            "fast_cost": candidate["cost"],
            "full_graph_cost": full[m]["best_cost"],
            "difference": delta,
            "evidence": full[m]["evidence"],
            "source": full[m]["source"],
        }
        regression.append(item)
        if abs(delta) > 5e-10:
            mismatches.append(item)

    payload = {
        "metadata": {
            "candidate_csv": str(args.input.resolve()),
            "full_graph_inputs": [
                str((results / "fixed_n4_scan_30.json").resolve()),
                str((results / "fixed_n4_scan_31_42.json").resolve()),
                str((results / "fixed_n4_scan_43_52_terminal_checkpoint.json").resolve()),
            ],
            "warning": "the fast table is an upper-bound discovery envelope; agreement through 42 is only a regression check",
        },
        "summary": {
            "candidate_row_count": len(rows),
            "integrity_error_count": len(integrity_errors),
            "full_graph_regression_count": len(regression),
            "completed_json_regression_count": sum(
                r["evidence"].startswith("completed") for r in regression
            ),
            "terminal_only_regression_count": sum(
                r["evidence"].startswith("captured") for r in regression
            ),
            "full_graph_mismatch_count": len(mismatches),
            "maximum_absolute_regression_difference": max(abs(r["difference"]) for r in regression),
        },
        "integrity_errors": integrity_errors,
        "full_graph_mismatches": mismatches,
        "full_graph_regression": regression,
    }
    output = results / "fixed_n4_fast_candidate_audit.json"
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))
    if integrity_errors or mismatches:
        raise SystemExit("fixed-n=4 fast candidate audit failed")


if __name__ == "__main__":
    main()
