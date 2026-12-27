"""Numerical/exact-combinatorial discovery scan for the fixed-n=4 problem.

The six nonnegative integer edge demands are enumerated up to S4 vertex
isomorphism.  Each fixed graph is polished by the convex dual solver.  This is
candidate discovery: floating comparisons are recorded with primal/dual gaps,
not presented as exact proof certificates.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import itertools
import json
import math
from pathlib import Path

from math_ai.core.polish import Edge, polish_graph, score_float

EDGE_PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
EDGE_INDEX = {edge: i for i, edge in enumerate(EDGE_PAIRS)}
PERMUTATIONS = tuple(itertools.permutations(range(4)))


def weak_compositions(total: int, length: int = 6):
    """Yield all length-part weak compositions of total."""
    for bars in itertools.combinations(range(total + length - 1), length - 1):
        previous = -1
        values = []
        for bar in bars + (total + length - 1,):
            values.append(bar - previous - 1)
            previous = bar
        yield tuple(values)


def permute_weights(weights: tuple[int, ...], permutation: tuple[int, ...]) -> tuple[int, ...]:
    result = [0] * 6
    for weight, (i, j) in zip(weights, EDGE_PAIRS):
        u, v = sorted((permutation[i], permutation[j]))
        result[EDGE_INDEX[(u, v)]] = weight
    return tuple(result)


def canonical(weights: tuple[int, ...]) -> tuple[int, ...]:
    return min(permute_weights(weights, permutation) for permutation in PERMUTATIONS)


def solve_graph(weights: tuple[int, ...]) -> dict[str, object]:
    active_vertices = sorted(
        {vertex for weight, pair in zip(weights, EDGE_PAIRS) if weight for vertex in pair}
    )
    if not active_vertices:
        return {
            "cost": 0.0,
            "dual": 0.0,
            "gap": 0.0,
            "x": [0.0, 0.0, 0.0, 0.0],
            "score": 0,
            "ambiguous_products": 0,
            "converged": True,
        }
    relabel = {old: new for new, old in enumerate(active_vertices)}
    edges = [
        Edge(relabel[i], relabel[j], weight)
        for weight, (i, j) in zip(weights, EDGE_PAIRS)
        if weight
    ]
    result = polish_graph(len(active_vertices), edges, tolerance=5e-14, max_sweeps=50_000)
    full_x = [0.0] * 4
    for old, new in relabel.items():
        full_x[old] = result.x[new]
    score, ambiguous = score_float(full_x, integer_guard=2e-9)
    return {
        "cost": result.feasible_cost,
        "dual": result.dual_value,
        "gap": result.feasible_cost - result.dual_value,
        "x": full_x,
        "score": score,
        "ambiguous_products": len(ambiguous),
        "converged": result.converged,
    }


def scan(maximum: int, minimum: int = 0) -> dict[str, object]:
    if minimum < 0 or maximum < minimum:
        raise ValueError("expected 0 <= minimum <= maximum")
    rows = []
    total_graphs = 0
    worst_gap = 0.0
    failures = 0
    for demand in range(minimum, maximum + 1):
        seen: set[tuple[int, ...]] = set()
        best_cost = math.inf
        minimizers: list[dict[str, object]] = []
        for weights in weak_compositions(demand):
            representative = canonical(weights)
            if representative in seen:
                continue
            seen.add(representative)
            solved = solve_graph(representative)
            total_graphs += 1
            worst_gap = max(worst_gap, float(solved["gap"]))
            if not solved["converged"]:
                failures += 1
            cost = float(solved["cost"])
            item = {"weights": representative, **solved}
            tolerance = 2e-10 * max(1.0, cost, best_cost if math.isfinite(best_cost) else 1.0)
            if cost < best_cost - tolerance:
                best_cost = cost
                minimizers = [item]
            elif abs(cost - best_cost) <= tolerance:
                minimizers.append(item)
        rows.append(
            {
                "M": demand,
                "isomorphism_classes": len(seen),
                "best_cost": best_cost,
                "minimizers": minimizers,
            }
        )
        print(
            json.dumps(
                {
                    "M": demand,
                    "classes": len(seen),
                    "best": best_cost,
                    "multiplicity": len(minimizers),
                }
            ),
            flush=True,
        )
    return {
        "minimum_M": minimum,
        "maximum_M": maximum,
        "isomorphism_classes_solved": total_graphs,
        "worst_primal_dual_gap": worst_gap,
        "nonconverged": failures,
        "rows": rows,
        "status": "numerical candidate discovery; fixed-graph proofs require exact or interval certificates",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=0)
    parser.add_argument("--max", type=int, default=30)
    parser.add_argument(
        "--out",
        type=Path,
        default=_ws.data_dir("results") / "fixed_n4_scan.json",
    )
    args = parser.parse_args()
    result = scan(args.max, args.min)
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "minimum_M",
                    "maximum_M",
                    "isomorphism_classes_solved",
                    "worst_primal_dual_gap",
                    "nonconverged",
                )
            }
        )
    )


if __name__ == "__main__":
    main()
