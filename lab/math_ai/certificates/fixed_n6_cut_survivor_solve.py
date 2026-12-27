#!/usr/bin/env python3
"""Numerically solve every pruned fixed-n=6 demand graph.

This is a discovery pass.  The cut/partition enumeration is exhaustive below
the supplied upper bound, but floating KKT values are not yet strict proof;
equality graphs are handed to a later exact reconstruction audit.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from itertools import combinations
from pathlib import Path

HERE = _ws.data_dir("verify")

from math_ai.certificates.fixed_graph_runner_support import (
    load_range_checkpoint,
    write_json_checkpoint,
)
from math_ai.core.polish import Edge, polish_graph

PAIRS = tuple(combinations(range(6), 2))
KEYS = tuple(f"w{i}{j}" for i, j in PAIRS)


def solve(weights: tuple[int, ...]):
    vertices = sorted({vertex for weight, pair in zip(weights, PAIRS) if weight for vertex in pair})
    relabel = {old: new for new, old in enumerate(vertices)}
    edges = [
        Edge(relabel[i], relabel[j], weight) for weight, (i, j) in zip(weights, PAIRS) if weight
    ]
    result = polish_graph(len(vertices), edges, tolerance=2e-14, max_sweeps=100_000)
    return vertices, result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=1)
    parser.add_argument("--max", type=int, default=15)
    args = parser.parse_args()
    prune_path = HERE / f"fixed_n6_cut_prune_{args.min}_{args.max}.json"
    prune = json.loads(_ws.read_text(prune_path, encoding="utf-8"))
    output = HERE / f"fixed_n6_cut_survivor_solve_{args.min}_{args.max}.json"
    payload = load_range_checkpoint(
        output,
        minimum=args.min,
        maximum=args.max,
        initial={
            "minimum_M": args.min,
            "maximum_M": args.max,
            "evidence_level": "exhaustive graph list plus floating KKT discovery; exact closure pending",
            "rows": [],
        },
    )
    rows: list[dict[str, object]] = payload["rows"]  # type: ignore[assignment]
    done = {int(row["M"]) for row in rows}
    prune_by_m = {int(row["M"]): row for row in prune["rows"]}

    for m in range(args.min, args.max + 1):
        if m in done:
            continue
        p = prune_by_m[m]
        solved = []
        nonconverged = 0
        worst_gap = 0.0
        with _ws.open_input(Path(p["survivor_csv"]), encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                weights = tuple(int(raw[key]) for key in KEYS)
                vertices, result = solve(weights)
                nonconverged += int(not result.converged)
                gap = result.feasible_cost - result.dual_value
                worst_gap = max(worst_gap, gap)
                solved.append(
                    {
                        "weights": list(weights),
                        "nonisolated_vertices": vertices,
                        "x_on_nonisolated_vertices_float": list(result.x),
                        "cost_float": result.feasible_cost,
                        "dual_float": result.dual_value,
                        "primal_dual_gap_float": gap,
                        "active_edges_in_compact_graph": [
                            index for index, value in enumerate(result.lambdas) if value > 1e-10
                        ],
                    }
                )
        assert len(solved) == int(p["canonical_survivors"])
        assert nonconverged == 0
        best = min(item["cost_float"] for item in solved)
        equality = [item for item in solved if abs(item["cost_float"] - best) < 1e-9]
        row = {
            "M": m,
            "canonical_survivors_solved": len(solved),
            "best_cost_float": best,
            "best_cost_square_float": best * best,
            "floating_equal_graph_orbits": len(equality),
            "floating_equal_candidates": equality,
            "second_cost_gap_float": min(
                (item["cost_float"] - best for item in solved if item["cost_float"] - best >= 1e-9),
                default=None,
            ),
            "worst_primal_dual_gap_float": worst_gap,
            "nonconverged": nonconverged,
        }
        rows.append(row)
        rows.sort(key=lambda item: int(item["M"]))
        write_json_checkpoint(output, payload)
        print(
            json.dumps(
                {
                    key: row[key]
                    for key in (
                        "M",
                        "canonical_survivors_solved",
                        "best_cost_square_float",
                        "floating_equal_graph_orbits",
                        "second_cost_gap_float",
                        "worst_primal_dual_gap_float",
                    )
                },
                ensure_ascii=False,
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
