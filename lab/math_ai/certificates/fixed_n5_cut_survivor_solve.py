#!/usr/bin/env python3
"""Solve every fixed-n=5 cut survivor and checkpoint dual certificates."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path

HERE = _ws.data_dir("verify")
from math_ai.core.polish import Edge, polish_graph

PAIRS = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))


def solve(weights: tuple[int, ...]):
    vertices = sorted({vertex for weight, pair in zip(weights, PAIRS) if weight for vertex in pair})
    relabel = {old: new for new, old in enumerate(vertices)}
    edges = [
        Edge(relabel[i], relabel[j], weight) for weight, (i, j) in zip(weights, PAIRS) if weight
    ]
    result = polish_graph(len(vertices), edges, tolerance=2e-14, max_sweeps=100_000)
    with localcontext() as context:
        context.prec = 100
        lambdas = [Decimal.from_float(value) for value in result.lambdas]
        sums = [Decimal(0)] * len(vertices)
        for value, edge in zip(lambdas, edges):
            sums[edge.i] += value
            sums[edge.j] += value
        dual = sum(
            (value * Decimal(edge.weight).ln() for value, edge in zip(lambdas, edges)), Decimal(0)
        )
        dual += sum((value - value * value.ln() for value in sums), Decimal(0))
        radius = Decimal("1e-70")
    return result, dual - radius, dual + radius


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=1)
    parser.add_argument("--max", type=int, default=20)
    args = parser.parse_args()
    prune_path = HERE / f"fixed_n5_cut_prune_{args.min}_{args.max}.json"
    prune = json.loads(_ws.read_text(prune_path, encoding="utf-8"))
    out = HERE / f"fixed_n5_cut_survivor_solve_{args.min}_{args.max}.json"
    payload = {"minimum_M": args.min, "maximum_M": args.max, "rows": []}
    if _ws.data_is_file(out):
        payload = json.loads(_ws.read_text(out, encoding="utf-8"))
    done = {int(row["M"]) for row in payload["rows"]}
    by_m = {int(row["M"]): row for row in prune["rows"]}
    keys = ("w01", "w02", "w03", "w04", "w12", "w13", "w14", "w23", "w24", "w34")
    for M in range(args.min, args.max + 1):
        if M in done:
            continue
        p = by_m[M]
        U = Decimal(p["U_130digit"])
        equality = []
        strict_min = None
        below = []
        nonconverged = 0
        worst_gap = 0.0
        solved_count = 0
        with _ws.open_input(Path(p["survivor_csv"]), encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                weights = tuple(int(raw[key]) for key in keys)
                result, dual_lo, dual_hi = solve(weights)
                solved_count += 1
                nonconverged += int(not result.converged)
                worst_gap = max(worst_gap, result.feasible_cost - result.dual_value)
                if abs(Decimal.from_float(result.feasible_cost) - U) < Decimal("1e-9"):
                    equality.append(
                        {
                            "weights": list(weights),
                            "cost_float": result.feasible_cost,
                            "dual_interval": [str(dual_lo), str(dual_hi)],
                            "x_on_nonisolated_vertices_float": list(result.x),
                            "active_edges_in_compact_graph": [
                                i for i, value in enumerate(result.lambdas) if value > 1e-10
                            ],
                        }
                    )
                else:
                    margin = dual_lo - U
                    if margin < Decimal("-1e-50"):
                        below.append({"weights": list(weights), "dual_lower": str(dual_lo)})
                    strict_min = margin if strict_min is None else min(strict_min, margin)
        assert solved_count == int(p["canonical_survivors"])
        assert not below
        assert not nonconverged
        assert equality
        if strict_min is not None:
            assert strict_min > Decimal("1e-10")
        row = {
            "M": M,
            "candidate_cost": str(U),
            "canonical_survivors_solved": solved_count,
            "equal_cost_candidate_count": len(equality),
            "equal_cost_candidates": equality,
            "minimum_certified_dual_margin_among_non_equal_graphs": (
                None if strict_min is None else str(strict_min)
            ),
            "worst_float_primal_dual_gap": worst_gap,
            "nonconverged": nonconverged,
            "dual_below_candidate": below,
        }
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        write_json_report(out, payload, atomic=True)
        print(
            json.dumps(
                {
                    key: row[key]
                    for key in (
                        "M",
                        "canonical_survivors_solved",
                        "equal_cost_candidate_count",
                        "minimum_certified_dual_margin_among_non_equal_graphs",
                        "worst_float_primal_dual_gap",
                    )
                },
                ensure_ascii=False,
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
