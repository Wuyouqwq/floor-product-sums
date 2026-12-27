"""Merge fixed-n=5 common grids, two-block radical families, and g4 fallback.

This is an exploratory candidate envelope, not a lower-bound proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path

from math_ai.theory.fixed_n4_closed_form_audit import closed_cost as g4_candidate_cost


@dataclass
class Candidate:
    cost: float = math.inf
    score: int = -1
    description: str = ""


def consider(best: list[Candidate], score: int, cost: float, description: str) -> None:
    if score <= 0:
        return
    index = min(score, len(best) - 1)
    if cost < best[index].cost - 1e-13:
        best[index] = Candidate(cost, score, description)


def floor_sqrt_product(a: int, b: int) -> int:
    return math.isqrt(a * b)


def main(common_path: Path, output_path: Path, maximum_m: int) -> None:
    score_max = maximum_m + 100
    best = [Candidate() for _ in range(score_max + 1)]

    with _ws.open_input(common_path, encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            score = int(row["score"])
            parts = tuple(int(row[f"q{i}"]) for i in range(5))
            description = f"common:d={row['d']}:q=" + ",".join(map(str, parts))
            consider(best, score, float(row["cost"]), description)

    # Two independent equal-coordinate cliques: (sqrt(a))^k U (sqrt(b))^(5-k).
    # Restrict a<=b and quotient k<->5-k symmetry by keeping k=1,2.
    for k in (1, 2):
        ell = 5 - k
        ck = k * (k - 1) // 2
        cell = ell * (ell - 1) // 2
        for a in range(1, score_max + 1):
            if ck * a > score_max:
                break
            for b in range(a, score_max + 1):
                score = ck * a + cell * b + k * ell * floor_sqrt_product(a, b)
                if score > score_max:
                    break
                cost = k * math.sqrt(a) + ell * math.sqrt(b)
                consider(best, score, cost, f"mixed_{k}x{ell}:a={a}:b={b}")

    # Same-square-class two-level blocks: (sqrt(a))^k U (c/sqrt(a))^(5-k).
    for k in range(1, 5):
        ell = 5 - k
        ck = k * (k - 1) // 2
        cell = ell * (ell - 1) // 2
        for a in range(1, score_max + 1):
            if ck * a > score_max:
                break
            c = 1
            while True:
                score = ck * a + k * ell * c + cell * (c * c // a)
                if score > score_max:
                    break
                cost = (k * a + ell * c) / math.sqrt(a)
                consider(best, score, cost, f"same_{k}x{ell}:a={a}:c={c}")
                c += 1

    # Fixed-n=4 candidate as a zero-coordinate fallback.
    for m in range(1, score_max + 1):
        cost, _ = g4_candidate_cost(m, precision=60)
        consider(best, m, float(cost), "support4_closed_candidate")

    threshold = list(best)
    for m in range(score_max - 1, 0, -1):
        if threshold[m + 1].cost < threshold[m].cost:
            threshold[m] = threshold[m + 1]

    written_output = _ws.output_path(output_path)
    with written_output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("M", "cost", "construction", "construction_score")
        )
        writer.writeheader()
        for m in range(1, maximum_m + 1):
            row = threshold[m]
            writer.writerow(
                {
                    "M": m,
                    "cost": format(row.cost, ".17g"),
                    "construction": row.description,
                    "construction_score": row.score,
                }
            )

    step_residues = {}
    steps = 0
    flat_lengths = []
    start = 1
    for m in range(1, maximum_m):
        if threshold[m].cost < threshold[m + 1].cost - 1e-12:
            steps += 1
            step_residues[m % 10] = step_residues.get(m % 10, 0) + 1
            flat_lengths.append((m - start + 1, start, m))
            start = m + 1
    kinds = {}
    for row in threshold[1 : maximum_m + 1]:
        kind = row.description.split(":", 1)[0]
        kinds[kind] = kinds.get(kind, 0) + 1
    result = {
        "common_input": str(common_path),
        "output": str(written_output),
        "maximum_M": maximum_m,
        "candidate_actual_steps_before_boundary": steps,
        "step_residues_mod_10": step_residues,
        "threshold_construction_kind_counts": kinds,
        "maximum_completed_platform_length": max(flat_lengths, default=(0, 0, 0)),
        "status": "exploratory fixed-n=5 candidate envelope; not a global proof",
    }
    write_json_report(output_path.with_suffix(".summary.json"), result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("common", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--maximum-m", type=int, default=1000)
    args = parser.parse_args()
    main(args.common, args.output, args.maximum_m)
