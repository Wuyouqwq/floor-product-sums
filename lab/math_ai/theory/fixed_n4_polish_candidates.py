"""Polish fixed floor graphs behind fixed-n=4 common-grid candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from pathlib import Path
import re

from math_ai.core.polish import Edge, graph_from_partition, polish_graph  # noqa: E402

PATTERN = re.compile(r"^common:d=(\d+):q=(\d+),(\d+),(\d+),(\d+)$")


def active_graph(parts: tuple[int, ...], denominator: int) -> tuple[int, tuple[Edge, ...]]:
    _, edges = graph_from_partition(parts, denominator)
    active = sorted({vertex for edge in edges for vertex in (edge.i, edge.j)})
    relabel = {old: new for new, old in enumerate(active)}
    return len(active), tuple(Edge(relabel[e.i], relabel[e.j], e.weight) for e in edges)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--residue", type=int, default=4)
    args = parser.parse_args()

    with _ws.open_input(args.input, encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))

    seen: set[str] = set()
    results = []
    for row in rows:
        m = int(row["M"])
        if args.residue >= 0 and m % 6 != args.residue:
            continue
        description = row["construction"]
        match = PATTERN.match(description)
        if not match or description in seen:
            continue
        seen.add(description)
        denominator, *raw_parts = map(int, match.groups())
        parts = tuple(raw_parts)
        n, edges = active_graph(parts, denominator)
        if n == 0:
            continue
        polished = polish_graph(n, edges, tolerance=5e-14, max_sweeps=100_000)
        grid_cost = sum(parts) / math.sqrt(denominator)
        demand = sum(edge.weight for edge in edges)
        results.append(
            {
                "M": m,
                "construction_score": int(row["construction_score"]),
                "floor_graph_weight": demand,
                "description": description,
                "grid_cost": grid_cost,
                "polished_feasible_cost": polished.feasible_cost,
                "dual_value": polished.dual_value,
                "grid_minus_polished": grid_cost - polished.feasible_cost,
                "primal_dual_gap": polished.feasible_cost - polished.dual_value,
                "x": polished.x,
                "lambdas": polished.lambdas,
                "converged": polished.converged,
                "max_kkt_residual": polished.max_kkt_residual,
                "sweeps": polished.sweeps,
            }
        )

    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", encoding="utf-8") as stream:
        for item in results:
            stream.write(json.dumps(item, ensure_ascii=False) + "\n")

    improvements = [item for item in results if item["grid_minus_polished"] > 1e-11]
    summary = {
        "input": str(args.input),
        "output": str(args.output),
        "unique_common_graphs": len(results),
        "converged": sum(bool(item["converged"]) for item in results),
        "polishable_count_gt_1e-11": len(improvements),
        "maximum_grid_minus_polished": max(
            (item["grid_minus_polished"] for item in results), default=0.0
        ),
        "worst_primal_dual_gap": max((item["primal_dual_gap"] for item in results), default=0.0),
        "largest_improvements": sorted(
            improvements, key=lambda item: item["grid_minus_polished"], reverse=True
        )[:20],
        "status": "fixed-graph numerical polishing; global lower bounds and exact certificates are separate",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
