"""Canonicalize grid-search output and construct its heuristic envelope."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from math_ai.patterns.family_envelope import classical_score_at_cost, generalized_backbone_at_cost
from math_ai.patterns.io import iter_csv_rows


def reduce_representation(parts: tuple[int, ...], denominator: int) -> tuple[tuple[int, ...], int]:
    parts = tuple(sorted(parts, reverse=True))
    while True:
        reduced = False
        k = 2
        while k * k <= denominator:
            if denominator % (k * k) == 0 and all(q % k == 0 for q in parts):
                denominator //= k * k
                parts = tuple(q // k for q in parts)
                reduced = True
                break
            k += 1
        if not reduced:
            return parts, denominator


def read_rows(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for raw in iter_csv_rows(
        path,
        required_fields=("parts", "cost_denominator", "score", "status"),
        delimiter="\t",
    ):
        parts, denominator = reduce_representation(
            tuple(int(q) for q in raw["parts"].split(",")), int(raw["cost_denominator"])
        )
        numerator = sum(parts)
        generalized, generalized_d, generalized_q = generalized_backbone_at_cost(
            numerator, denominator
        )
        classical = classical_score_at_cost(numerator, denominator)
        rows.append(
            {
                "score": int(raw["score"]),
                "cost_numerator": numerator,
                "cost_denominator": denominator,
                "cost_squared": Fraction(numerator * numerator, denominator),
                "cost": numerator / math.sqrt(denominator),
                "family": "grid",
                "parameters": f"D={denominator},L={numerator},r={len(parts)}",
                "status": raw["status"],
                "classical_score_at_cost": classical,
                "surplus_over_classical": int(raw["score"]) - classical,
                "generalized_backbone_score": generalized,
                "generalized_backbone_d": generalized_d,
                "generalized_backbone_q": generalized_q,
                "surplus_over_generalized": int(raw["score"]) - generalized,
                "r": len(parts),
                "parts": ",".join(map(str, parts)),
            }
        )
    unique: dict[tuple[object, ...], dict[str, object]] = {}
    for row in rows:
        key = (row["score"], row["cost_squared"], row["cost_denominator"], row["parts"])
        unique[key] = row
    return list(unique.values())


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    fields = [
        "score",
        "cost_numerator",
        "cost_denominator",
        "cost_squared",
        "cost",
        "family",
        "parameters",
        "status",
        "classical_score_at_cost",
        "surplus_over_classical",
        "r",
        "parts",
        "generalized_backbone_score",
        "generalized_backbone_d",
        "generalized_backbone_q",
        "surplus_over_generalized",
    ]
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            cooked = dict(row)
            square = cooked["cost_squared"]
            assert isinstance(square, Fraction)
            cooked["cost_squared"] = f"{square.numerator}/{square.denominator}"
            writer.writerow(cooked)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("--out-prefix", type=Path, default=Path("grid"))
    args = parser.parse_args()
    rows = read_rows(args.input)
    rows.sort(key=lambda r: (r["cost_squared"], -int(r["score"]), str(r["parts"])))

    # Group equal costs before updating the running score, retaining all
    # distinct best partitions at a newly visible event as multiplicity clues.
    by_cost: dict[Fraction, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        by_cost[row["cost_squared"]].append(row)
    frontier: list[dict[str, object]] = []
    novel: list[dict[str, object]] = []
    backbone_ties: list[dict[str, object]] = []
    previous_grid_score = -1
    for cost_squared in sorted(by_cost):
        group = by_cost[cost_squared]
        group_best = max(int(r["score"]) for r in group)
        classical = max(int(r["classical_score_at_cost"]) for r in group)
        threshold = max(previous_grid_score, classical)
        if group_best > threshold:
            frontier.extend(r for r in group if int(r["score"]) == group_best)
        generalized = max(int(r["generalized_backbone_score"]) for r in group)
        generalized_threshold = max(previous_grid_score, generalized)
        if group_best > generalized_threshold:
            novel.extend(r for r in group if int(r["score"]) == group_best)
        elif group_best == generalized and group_best > previous_grid_score:
            backbone_ties.extend(r for r in group if int(r["score"]) == group_best)
        previous_grid_score = max(previous_grid_score, group_best)

    all_path = args.out_prefix.with_name(args.out_prefix.name + "_canonical.csv")
    frontier_path = args.out_prefix.with_name(args.out_prefix.name + "_frontier.csv")
    predictions_path = args.out_prefix.with_name(args.out_prefix.name + "_predictions.csv")
    novel_path = args.out_prefix.with_name(args.out_prefix.name + "_novel_vs_generalized.csv")
    ties_path = args.out_prefix.with_name(args.out_prefix.name + "_generalized_ties.csv")
    write_csv(all_path, rows)
    write_csv(frontier_path, frontier)
    write_csv(predictions_path, [r for r in frontier if int(r["score"]) > 100])
    write_csv(novel_path, novel)
    write_csv(ties_path, backbone_ties)
    print(f"canonical rows: {len(rows)}; heuristic frontier events/types: {len(frontier)}")
    print(f"above-100 prediction types: {sum(int(r['score']) > 100 for r in frontier)}")
    print(f"novel versus all homogeneous-tail d families: {len(novel)} types")
    for row in novel:
        if int(row["score"]) > 100:
            print(
                f"M={row['score']} cost={row['cost']:.12g} D={row['cost_denominator']} "
                f"parts={row['parts']} surplus_generalized={row['surplus_over_generalized']}"
            )


if __name__ == "__main__":
    main()
