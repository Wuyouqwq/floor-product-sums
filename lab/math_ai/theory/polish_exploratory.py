"""Numerically polish every witness on the merged exploratory envelope."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
import math

from ._io import write_json, write_jsonl
from math_ai.core.polish import graph_from_partition, polish_graph

HERE = _ws.data_dir("results")


def parse_witness(text: str) -> tuple[int, tuple[int, ...]]:
    d_text, parts_text = text.split(":", 1)
    parts = tuple(map(int, parts_text.split(","))) if parts_text else ()
    return int(d_text.removeprefix("d=")), parts


def main() -> None:
    source = HERE / "exploratory_frontier.csv"
    records = []
    for row in csv.DictReader(_ws.open_input(source, encoding="utf-8")):
        for witness in row["witnesses"].split(";"):
            d, parts = parse_witness(witness)
            if not parts:
                continue
            n, edges = graph_from_partition(parts, d)
            if not edges:
                continue
            result = polish_graph(n, edges, tolerance=5e-14, max_sweeps=500_000)
            grid_cost = sum(parts) / math.sqrt(d)
            records.append(
                {
                    "step_score": int(row["step_score"]),
                    "d": d,
                    "parts": list(parts),
                    "support": n,
                    "positive_edge_count": len(edges),
                    "grid_cost": grid_cost,
                    "polished_feasible_cost": result.feasible_cost,
                    "dual_value": result.dual_value,
                    "grid_minus_polished": grid_cost - result.feasible_cost,
                    "primal_dual_gap": result.feasible_cost - result.dual_value,
                    "max_kkt_residual": result.max_kkt_residual,
                    "sweeps": result.sweeps,
                    "converged": result.converged,
                    "polished_x": list(result.x),
                }
            )
    records.sort(
        key=lambda item: (
            -item["grid_minus_polished"],
            item["step_score"],
            item["d"],
            item["parts"],
        )
    )
    write_jsonl(HERE / "polished_exploratory.jsonl", records, separators=(",", ":"))
    improvements = [record for record in records if record["grid_minus_polished"] > 1e-9]
    write_json(HERE / "polish_improvements.json", improvements, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {
                "record_count": len(records),
                "converged_count": sum(record["converged"] for record in records),
                "improvement_over_1e-9_count": len(improvements),
                "largest_improvement": max(
                    (record["grid_minus_polished"] for record in records), default=0.0
                ),
                "largest_primal_dual_gap": max(
                    (record["primal_dual_gap"] for record in records), default=0.0
                ),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
