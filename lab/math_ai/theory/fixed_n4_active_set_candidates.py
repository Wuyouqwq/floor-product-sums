"""Active-support KKT polishing of fixed-n=4 common-grid candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from pathlib import Path
import re

from math_ai.core.fixed_graph_active_set import solve_by_active_sets  # noqa: E402
from math_ai.core.polish import Edge, graph_from_partition  # noqa: E402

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

    seen = set()
    results = []
    failures = []
    for row in rows:
        m = int(row["M"])
        if args.residue >= 0 and m % 6 != args.residue:
            continue
        description = row["construction"]
        match = PATTERN.match(description)
        if match is None or description in seen:
            continue
        seen.add(description)
        denominator, *raw_parts = map(int, match.groups())
        parts = tuple(raw_parts)
        n, edges = active_graph(parts, denominator)
        try:
            solved = solve_by_active_sets(n, edges, tolerance=3e-10)
        except ArithmeticError as error:
            failures.append({"M": m, "description": description, "error": str(error)})
            continue
        grid_cost = sum(parts) / math.sqrt(denominator)
        results.append(
            {
                "M": m,
                "construction_score": int(row["construction_score"]),
                "description": description,
                "weights": [edge.weight for edge in edges],
                "grid_cost": grid_cost,
                "polished_cost": solved.cost,
                "grid_minus_polished": grid_cost - solved.cost,
                "x": solved.x,
                "active_edge_indices": solved.active_edge_indices,
                "lambdas": solved.lambdas,
                "maximum_constraint_deficit": solved.maximum_constraint_deficit,
                "stationarity_residual": solved.stationarity_residual,
                "tight_equation_residual": solved.tight_equation_residual,
            }
        )

    with _ws.output_path(args.output).open("w", encoding="utf-8") as stream:
        for item in results:
            stream.write(json.dumps(item, ensure_ascii=False) + "\n")
    improvements = [item for item in results if item["grid_minus_polished"] > 1e-11]
    summary = {
        "input": str(args.input),
        "output": str(args.output),
        "solved": len(results),
        "failures": failures,
        "strict_improvements": len(improvements),
        "maximum_improvement": max(
            (item["grid_minus_polished"] for item in improvements), default=0.0
        ),
        "largest_improvements": sorted(
            improvements, key=lambda item: item["grid_minus_polished"], reverse=True
        )[:20],
        "status": "numerical KKT active-support census; exact/interval certificates remain separate",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
