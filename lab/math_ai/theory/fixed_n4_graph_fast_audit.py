"""Exact Decimal audit for the C++ triangle-pendant graph stress search."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

from math_ai.theory.fixed_n4_tight4 import coordinates, cost, maximum_deficit

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def minimum_multiplier(active: tuple[int, ...], x: tuple[Decimal, ...]) -> Decimal:
    adjacency = [set() for _ in range(4)]
    for index in active:
        i, j = PAIRS[index]
        adjacency[i].add(j)
        adjacency[j].add(i)
    pendant = next(vertex for vertex in range(4) if len(adjacency[vertex]) == 1)
    attachment = next(iter(adjacency[pendant]))
    v, w = [vertex for vertex in range(4) if vertex not in (pendant, attachment)]
    residual = x[attachment] - x[pendant]
    values = (
        x[pendant],
        (residual + x[v] - x[w]) / 2,
        (residual - x[v] + x[w]) / 2,
        (x[v] + x[w] - residual) / 2,
    )
    return min(values)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rows = list(csv.DictReader(_ws.open_input(args.input, encoding="utf-8", newline="")))
    failures = []
    improvements = []
    maximum_cost_error = Decimal(0)
    for row in rows:
        m = int(row["M"])
        weights = tuple(int(row[key]) for key in ("w01", "w02", "w03", "w12", "w13", "w23"))
        active = tuple(map(int, row["active"]))
        if min(weights) <= 0 or sum(weights) != m:
            failures.append({"M": m, "type": "weights", "weights": weights})
            continue
        try:
            x = coordinates(weights, active, precision=140)
            value = cost(weights, active, precision=140)
        except ValueError as error:
            failures.append({"M": m, "type": "support", "error": str(error)})
            continue
        deficit = maximum_deficit(weights, x)
        multiplier = minimum_multiplier(active, x)
        stored = Decimal(row["cost"])
        error = abs(value - stored)
        maximum_cost_error = max(maximum_cost_error, error)
        if deficit > Decimal("1e-100"):
            failures.append({"M": m, "type": "feasibility", "deficit": str(deficit)})
        if multiplier < Decimal("-1e-100"):
            failures.append({"M": m, "type": "multiplier", "minimum": str(multiplier)})
        if error > Decimal("3e-12"):
            failures.append({"M": m, "type": "cost", "error": str(error)})
        initial = Decimal(row["initial_cost"])
        if value + Decimal("2e-10") < initial:
            improvements.append({"M": m, "delta": str(initial - value)})

    result = {
        "input": str(args.input),
        "rows": len(rows),
        "all_exact_checks_pass": not failures,
        "failures": failures[:100],
        "strict_improvements_over_input": improvements,
        "maximum_decimal_vs_double_cost_error": str(maximum_cost_error),
        "status": "exact fixed-graph audit; stress search remains heuristic over graph space",
    }
    _ws.output_path(args.output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
