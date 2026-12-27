"""Certify and merge local integer-demand improvements for fixed n=4.

The local search is numerical and heuristic.  This merger accepts only graph
states whose fixed-graph optimum can be reconstructed with one of two exact
structures already audited in this project:

* a graph with a vertex-swap symmetry, reduced to ``(a,b,e,c)``;
* a four-edge KKT support that is a triangle with one pendant edge.

Thus the merged rows remain exact algebraic feasible constructions, even
though the surrounding integer-graph search is not globally exhaustive.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import csv
from decimal import Decimal
import json
from pathlib import Path

HERE = _ws.data_dir("results")

from math_ai.theory.fixed_n4_fast_audit import exact_candidate  # noqa: E402
from math_ai.theory.fixed_n4_symmetric_polish import (
    reduced_value,
    symmetric_reductions,
)  # noqa: E402
from math_ai.theory.fixed_n4_tight4 import (
    cost as tight4_cost,
    coordinates,
    maximum_deficit,
)  # noqa: E402

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def matrix_from_weights(weights: tuple[int, ...]) -> list[list[int]]:
    matrix = [[0] * 4 for _ in range(4)]
    for (i, j), weight in zip(PAIRS, weights):
        matrix[i][j] = matrix[j][i] = weight
    return matrix


def exact_structures(item: dict[str, object]):
    weights = tuple(map(int, item["final_weights"]))
    numerical_cost = Decimal(str(item["final_cost"]))

    matrix = matrix_from_weights(weights)
    for _vertices, demands in symmetric_reductions(matrix):
        a, b, e, c = demands
        value, _, _, _ = reduced_value(a, b, e, c, precision=120)
        if abs(value - numerical_cost) <= Decimal("2e-8"):
            yield value, f"symmetric:a={a}:b={b}:e={e}:c={c}", "symmetric"

    result = item["active_result"]
    assert isinstance(result, dict)
    active = tuple(map(int, result["active_edge_indices"]))
    if len(active) == 4:
        try:
            x = coordinates(weights, active, precision=140)
            deficit = maximum_deficit(weights, x)
            value = tight4_cost(weights, active, precision=140)
        except ValueError:
            pass
        else:
            if deficit <= Decimal("1e-100") and abs(value - numerical_cost) <= Decimal("2e-8"):
                description = (
                    f"tight4:w={','.join(map(str, weights))}:h={''.join(map(str, active))}"
                )
                yield value, description, "triangle_pendant"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("local_jsonl", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with _ws.open_input(args.baseline, encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))

    candidates: dict[int, tuple[Decimal, str, str, dict[str, object]]] = {}
    uncertified = []
    with _ws.open_input(args.local_jsonl, encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            item = json.loads(line)
            if Decimal(str(item["improvement"])) <= Decimal("1e-11"):
                continue
            options = list(exact_structures(item))
            if not options:
                uncertified.append(
                    {
                        "M": int(item["M"]),
                        "weights": item["final_weights"],
                        "active": item["active_result"]["active_edge_indices"],
                        "numerical_cost": item["final_cost"],
                    }
                )
                continue
            value, description, kind = min(options, key=lambda option: option[0])
            m = int(item["M"])
            if m not in candidates or value < candidates[m][0]:
                candidates[m] = value, description, kind, item

    merged = []
    replacements = []
    for row in rows:
        m = int(row["M"])
        candidate = candidates.get(m)
        if candidate is None:
            merged.append(row)
            continue
        old_score = int(row["construction_score"])
        _, old_cost = exact_candidate(row["construction"], old_score, precision=120)
        value, description, kind, item = candidate
        tolerance = Decimal("2e-18") * max(Decimal(1), abs(old_cost))
        if value + tolerance >= old_cost:
            merged.append(row)
            continue
        score = sum(map(int, item["final_weights"]))
        new_row = {
            "M": str(m),
            "cost": format(value, ".21g"),
            "construction": description,
            "construction_score": str(score),
        }
        merged.append(new_row)
        replacements.append(
            {
                "M": m,
                "old": row["construction"],
                "new": description,
                "kind": kind,
                "delta": str(old_cost - value),
                "path_length": len(item["path"]),
            }
        )

    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("M", "cost", "construction", "construction_score")
        )
        writer.writeheader()
        writer.writerows(merged)

    summary = {
        "baseline": str(args.baseline),
        "local_jsonl": str(args.local_jsonl),
        "output": str(args.output),
        "certified_candidates": len(candidates),
        "uncertified_numerical_improvements": uncertified,
        "replacement_count": len(replacements),
        "replacement_kinds": dict(Counter(item["kind"] for item in replacements)),
        "largest_replacements": sorted(
            replacements, key=lambda item: Decimal(item["delta"]), reverse=True
        )[:30],
        "status": "exact-structure candidate merge; local graph search is not exhaustive",
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
