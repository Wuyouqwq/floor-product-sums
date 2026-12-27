#!/usr/bin/env python3
"""Solve all exact-cut survivors and emit checkpointed dual certificates."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path

HERE = _ws.data_dir("verify")

from math_ai.certificates.fixed_graph_runner_support import (
    load_range_checkpoint,
    write_json_checkpoint,
)
from math_ai.core.polish import Edge, polish_graph  # noqa: E402
from math_ai.theory.fixed_n4_closed_form_audit import closed_cost  # noqa: E402

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def solve(weights: tuple[int, ...]):
    vertices = sorted({v for w, pair in zip(weights, PAIRS) if w for v in pair})
    relabel = {old: new for new, old in enumerate(vertices)}
    edges = [Edge(relabel[i], relabel[j], w) for w, (i, j) in zip(weights, PAIRS) if w]
    result = polish_graph(len(vertices), edges, tolerance=2e-14, max_sweeps=100_000)
    # Treat the binary64 multipliers as exact decimal inputs.  Decimal.ln is
    # correctly rounded; 100-digit evaluation plus a 1e-70 deduction gives a
    # conservative enclosure far wider than the accumulated rounding error.
    with localcontext() as context:
        context.prec = 100
        lambdas = [Decimal.from_float(value) for value in result.lambdas]
        sums = [Decimal(0)] * len(vertices)
        for value, edge in zip(lambdas, edges):
            sums[edge.i] += value
            sums[edge.j] += value
        dual = sum(
            (value * Decimal(edge.weight).ln() for value, edge in zip(lambdas, edges)),
            Decimal(0),
        )
        dual += sum((value - value * value.ln() for value in sums), Decimal(0))
        interval_radius = Decimal("1e-70")
    return result, dual - interval_radius, dual + interval_radius


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=55)
    parser.add_argument("--max", type=int, default=100)
    args = parser.parse_args()
    prune = json.loads(
        _ws.read_text(HERE / f"fixed_n4_cut_prune_{args.min}_{args.max}.json", encoding="utf-8")
    )
    out = HERE / f"fixed_n4_cut_survivor_solve_{args.min}_{args.max}.json"
    payload = load_range_checkpoint(
        out,
        minimum=args.min,
        maximum=args.max,
        initial={"minimum_M": args.min, "maximum_M": args.max, "rows": []},
    )
    done = {int(row["M"]) for row in payload["rows"]}
    prune_by_m = {int(row["M"]): row for row in prune["rows"]}
    for M in range(args.min, args.max + 1):
        if M in done:
            continue
        U, branch = closed_cost(M, precision=100)
        candidates = []
        strict_min_margin: Decimal | None = None
        worst_gap = 0.0
        nonconverged = 0
        below = []
        path = Path(prune_by_m[M]["survivor_csv"])
        solved_count = 0
        with _ws.open_input(path, encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                weights = tuple(int(raw[key]) for key in raw)
                result, dual_lo, dual_hi = solve(weights)
                solved_count += 1
                worst_gap = max(worst_gap, result.feasible_cost - result.dual_value)
                nonconverged += int(not result.converged)
                margin = dual_lo - U
                is_equal_candidate = abs(Decimal.from_float(result.feasible_cost) - U) < Decimal(
                    "1e-9"
                )
                if is_equal_candidate:
                    candidates.append(
                        {
                            "weights": list(weights),
                            "cost_float": result.feasible_cost,
                            "dual_interval": [str(dual_lo), str(dual_hi)],
                            "x_float": list(result.x),
                            "active_edges": [
                                index for index, value in enumerate(result.lambdas) if value > 1e-10
                            ],
                        }
                    )
                else:
                    if margin < Decimal("-1e-50"):
                        below.append({"weights": list(weights), "dual_lower": str(dual_lo)})
                    if strict_min_margin is None or margin < strict_min_margin:
                        strict_min_margin = margin
        assert solved_count == int(prune_by_m[M]["canonical_cut_survivors"])
        assert not below
        assert nonconverged == 0
        assert candidates
        assert strict_min_margin is None or strict_min_margin > Decimal("1e-8")
        row = {
            "M": M,
            "branch": branch,
            "closed_cost": str(U),
            "canonical_cut_survivors_solved": solved_count,
            "worst_float_primal_dual_gap": worst_gap,
            "minimum_certified_dual_margin_among_non_equal_graphs": (
                None if strict_min_margin is None else str(strict_min_margin)
            ),
            "equal_cost_candidate_count": len(candidates),
            "equal_cost_candidates": candidates,
            "nonconverged": nonconverged,
            "dual_below_closed": below,
        }
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        write_json_checkpoint(out, payload)
        print(
            json.dumps(
                {
                    key: row[key]
                    for key in (
                        "M",
                        "canonical_cut_survivors_solved",
                        "minimum_certified_dual_margin_among_non_equal_graphs",
                        "equal_cost_candidate_count",
                        "worst_float_primal_dual_gap",
                    )
                },
                ensure_ascii=False,
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
