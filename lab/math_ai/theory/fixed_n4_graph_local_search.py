"""Local integer-demand search for the difficult ``M = 4 (mod 6)`` n=4 layer.

The common-denominator search discovers a positive integer demand graph with
six edge weights summing to ``M``.  Its fixed-graph convex optimum need not be
represented by the original common denominator, and a neighbouring integer
graph can also have a smaller optimum.  This script performs steepest descent
on the exact-weight graph layer: a move transfers one unit from one edge to
another, keeping the total demand exactly ``M``.

Each graph value is computed independently with the exhaustive KKT
active-support solver.  The search is heuristic (a local optimum is not a
global graph enumeration), but every returned state is a rigorous feasible
upper-bound graph once its KKT result is interval/exact-certified.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import asdict
import json
import math
from pathlib import Path
import random
import re
from typing import Iterable

from math_ai.core.fixed_graph_active_set import ActiveSetResult, solve_by_active_sets  # noqa: E402
from math_ai.core.polish import Edge  # noqa: E402

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
COMMON_PATTERN = re.compile(r"^common:d=(\d+):q=(\d+),(\d+),(\d+),(\d+)$")
SYMMETRIC_PATTERN = re.compile(r"^symmetric:a=(\d+):b=(\d+):e=(\d+):c=(\d+)$")
TIGHT4_PATTERN = re.compile(r"^tight4:w=([0-9,]+):h=([0-9]+)$")


def solve_weights(weights: tuple[int, ...]) -> ActiveSetResult:
    if len(weights) != 6 or min(weights) <= 0:
        raise ValueError("this local search expects six positive edge demands")
    edges = tuple(Edge(i, j, weight) for (i, j), weight in zip(PAIRS, weights))
    return solve_by_active_sets(4, edges, tolerance=3e-10)


def neighbours(weights: tuple[int, ...]) -> Iterable[tuple[int, ...]]:
    """Yield all one-unit edge transfers, preserving positivity and total."""
    for source in range(6):
        if weights[source] <= 1:
            continue
        for destination in range(6):
            if destination == source:
                continue
            updated = list(weights)
            updated[source] -= 1
            updated[destination] += 1
            yield tuple(updated)


def actual_floor_score(result: ActiveSetResult) -> int:
    return sum(math.floor(result.x[i] * result.x[j] + 2e-9) for i, j in PAIRS)


def weights_from_description(description: str) -> tuple[int, ...] | None:
    match = COMMON_PATTERN.match(description)
    if match:
        denominator, *raw_parts = map(int, match.groups())
        parts = tuple(raw_parts)
        return tuple(parts[i] * parts[j] // denominator for i, j in PAIRS)
    match = SYMMETRIC_PATTERN.match(description)
    if match:
        a, b, e, c = map(int, match.groups())
        return a, b, e, b, e, c
    match = TIGHT4_PATTERN.match(description)
    if match:
        return tuple(map(int, match.group(1).split(",")))
    return None


def load_rows(
    path: Path, minimum_m: int, maximum_m: int | None = None
) -> tuple[list[dict[str, object]], int]:
    rows: list[dict[str, object]] = []
    skipped = 0
    if path.suffix.lower() == ".csv":
        with _ws.open_input(path, encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                m = int(raw["M"])
                if m < minimum_m or (maximum_m is not None and m > maximum_m) or m % 6 != 4:
                    continue
                weights = weights_from_description(raw["construction"])
                if weights is None or min(weights) <= 0:
                    skipped += 1
                    continue
                rows.append(
                    {
                        "M": m,
                        "weights": list(weights),
                        "polished_cost": float(raw["cost"]),
                        "description": raw["construction"],
                    }
                )
        return rows, skipped

    with _ws.open_input(path, encoding="utf-8") as stream:
        for line in stream:
            if line.strip():
                item = json.loads(line)
                m = int(item["M"])
                if m >= minimum_m and (maximum_m is None or m <= maximum_m):
                    rows.append(item)
    return rows, skipped


def descend(
    start: tuple[int, ...],
    *,
    maximum_steps: int,
    tolerance: float,
) -> tuple[tuple[int, ...], ActiveSetResult, list[dict[str, object]], int, int]:
    cache: dict[tuple[int, ...], ActiveSetResult] = {}

    def solve(state: tuple[int, ...]) -> ActiveSetResult:
        if state not in cache:
            cache[state] = solve_weights(state)
        return cache[state]

    current = start
    current_result = solve(current)
    path: list[dict[str, object]] = []
    rejected_solver_failures = 0
    for step in range(maximum_steps):
        best_state = current
        best_result = current_result
        for candidate in neighbours(current):
            try:
                solved = solve(candidate)
            except ArithmeticError:
                rejected_solver_failures += 1
                continue
            if solved.cost < best_result.cost - tolerance:
                best_state, best_result = candidate, solved
        if best_state == current:
            break
        path.append(
            {
                "step": step + 1,
                "weights": list(best_state),
                "cost": best_result.cost,
                "improvement": current_result.cost - best_result.cost,
            }
        )
        current, current_result = best_state, best_result
    return current, current_result, path, len(cache), rejected_solver_failures


def random_kick(weights: tuple[int, ...], moves: int, generator: random.Random) -> tuple[int, ...]:
    updated = list(weights)
    for _ in range(moves):
        sources = [index for index, weight in enumerate(updated) if weight > 1]
        source = generator.choice(sources)
        destinations = [index for index in range(6) if index != source]
        destination = generator.choice(destinations)
        updated[source] -= 1
        updated[destination] += 1
    return tuple(updated)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--maximum-steps", type=int, default=100)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--minimum-M", type=int, default=1)
    parser.add_argument("--maximum-M", type=int)
    parser.add_argument("--tolerance", type=float, default=2e-11)
    parser.add_argument("--restarts", type=int, default=0)
    parser.add_argument("--kick-size", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20260819)
    args = parser.parse_args()

    rows, skipped_unsupported = load_rows(args.input, args.minimum_M, args.maximum_M)
    if args.limit is not None:
        rows = rows[: args.limit]

    output = []
    failures = []
    for index, row in enumerate(rows, 1):
        start = tuple(map(int, row["weights"]))
        try:
            final, solved, path, evaluations, rejected_solver_failures = descend(
                start,
                maximum_steps=args.maximum_steps,
                tolerance=args.tolerance,
            )
        except (ArithmeticError, ValueError, numpy.linalg.LinAlgError) as error:  # type: ignore[name-defined]
            failures.append({"M": row["M"], "error": repr(error)})
            continue
        winning_restart = 0
        generator = random.Random(args.seed + int(row["M"]))
        for restart in range(1, args.restarts + 1):
            kick_moves = 2 + (restart - 1) % max(1, args.kick_size - 1)
            kicked = random_kick(final, kick_moves, generator)
            try:
                (
                    candidate,
                    candidate_result,
                    candidate_path,
                    candidate_evaluations,
                    candidate_failures,
                ) = descend(
                    kicked,
                    maximum_steps=args.maximum_steps,
                    tolerance=args.tolerance,
                )
            except (ArithmeticError, ValueError, numpy.linalg.LinAlgError):  # type: ignore[name-defined]
                continue
            evaluations += candidate_evaluations
            rejected_solver_failures += candidate_failures
            if candidate_result.cost < solved.cost - args.tolerance:
                final, solved = candidate, candidate_result
                path = [
                    {
                        "restart": restart,
                        "kick_moves": kick_moves,
                        "kicked_weights": list(kicked),
                    },
                    *candidate_path,
                ]
                winning_restart = restart
        initial_cost = float(row["polished_cost"])
        output.append(
            {
                "M": int(row["M"]),
                "start_weights": list(start),
                "final_weights": list(final),
                "initial_cost": initial_cost,
                "final_cost": solved.cost,
                "improvement": initial_cost - solved.cost,
                "actual_floor_score": actual_floor_score(solved),
                "active_result": asdict(solved),
                "path": path,
                "winning_restart": winning_restart,
                "graph_evaluations": evaluations,
                "rejected_solver_failures": rejected_solver_failures,
            }
        )
        if index % 100 == 0:
            print(f"processed {index}/{len(rows)}", flush=True)

    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", encoding="utf-8") as stream:
        for item in output:
            stream.write(json.dumps(item, ensure_ascii=False) + "\n")

    improved = [item for item in output if item["improvement"] > args.tolerance]
    summary = {
        "input": str(args.input),
        "output": str(args.output),
        "processed": len(output),
        "failures": failures,
        "skipped_unsupported_seed_rows": skipped_unsupported,
        "strict_graph_improvements": len(improved),
        "maximum_improvement": max((item["improvement"] for item in improved), default=0.0),
        "total_graph_evaluations": sum(item["graph_evaluations"] for item in output),
        "total_rejected_solver_failures": sum(item["rejected_solver_failures"] for item in output),
        "restarts_per_row": args.restarts,
        "kick_size": args.kick_size,
        "largest_improvements": sorted(
            improved, key=lambda item: item["improvement"], reverse=True
        )[:20],
        "status": "heuristic one-unit-transfer local optima on exact graph-weight layers",
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    # numpy is imported lazily only for the exception type, keeping the module's
    # public surface small while matching the numerical solver dependency.
    import numpy

    main()
