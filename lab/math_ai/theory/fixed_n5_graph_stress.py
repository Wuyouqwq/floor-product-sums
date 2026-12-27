"""Safe non-symmetric integer-demand graph stress test for fixed n=5.

Seeds are generated directly from the optimal four-plus-one family for every
even 20<=M<=1000.  Up to graph isomorphism, the search exhausts all unit-edge
transfer states through radius two, radius three on a deterministic residue
sample, and adds reproducible random kicks.  Each graph is solved by the full
positive-KKT active-support enumerator with an absolute product-feasibility
tolerance.  This is a bounded graph search, not a global proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import hashlib
import itertools
import json
import math
from pathlib import Path
import random


from math_ai.core.fixed_graph_active_set import solve_by_active_sets  # noqa: E402
from math_ai.core.polish import Edge  # noqa: E402
from math_ai.theory.fixed_n5_report_io import write_json_report  # noqa: E402

PAIRS = tuple((i, j) for i in range(5) for j in range(i + 1, 5))
PAIR_INDEX = {pair: index for index, pair in enumerate(PAIRS)}
PERMUTATION_MAPS = tuple(
    tuple(PAIR_INDEX[tuple(sorted((permutation[i], permutation[j])))] for i, j in PAIRS)
    for permutation in itertools.permutations(range(5))
)
J_BY_N_MOD_10 = (0, 1, 0, 1, 0, 1, 2, 1, 2, 1)
ABSOLUTE_FEASIBILITY_TOLERANCE = 1e-9
NUMERICAL_IMPROVEMENT_TOLERANCE = 2e-9


def parameters(N: int) -> tuple[int, int]:
    q, s = divmod(N, 10)
    j = J_BY_N_MOD_10[s]
    a = 2 * q + j
    return a, (N - 3 * a) // 2


def family_cost(N: int, a: int) -> float:
    return (N + 5 * a) / (2 * math.sqrt(a))


def canonical(weights: tuple[int, ...]) -> tuple[int, ...]:
    return min(tuple(weights[index] for index in mapping) for mapping in PERMUTATION_MAPS)


def neighbours(weights: tuple[int, ...]) -> set[tuple[int, ...]]:
    result = set()
    for source, weight in enumerate(weights):
        if weight <= 1:
            continue
        for destination in range(len(weights)):
            if destination == source:
                continue
            updated = list(weights)
            updated[source] -= 1
            updated[destination] += 1
            result.add(canonical(tuple(updated)))
    return result


def ball(seed: tuple[int, ...], radius: int) -> set[tuple[int, ...]]:
    origin = canonical(seed)
    seen = {origin}
    frontier = {origin}
    for _ in range(radius):
        new = set()
        for weights in frontier:
            new.update(neighbours(weights))
        new -= seen
        seen.update(new)
        frontier = new
    seen.remove(origin)
    return seen


def random_kicks(
    seed: tuple[int, ...], *, count: int, maximum_moves: int, random_seed: int
) -> set[tuple[int, ...]]:
    generator = random.Random(random_seed)
    result = set()
    for sample in range(count):
        weights = list(seed)
        moves = 3 + sample % max(1, maximum_moves - 2)
        for _ in range(moves):
            sources = [index for index, weight in enumerate(weights) if weight > 1]
            source = generator.choice(sources)
            destination = generator.randrange(9)
            if destination >= source:
                destination += 1
            weights[source] -= 1
            weights[destination] += 1
        result.add(canonical(tuple(weights)))
    return result


def solve_graph(weights: tuple[int, ...]):
    edges = tuple(Edge(i, j, weight) for (i, j), weight in zip(PAIRS, weights) if weight > 0)
    return solve_by_active_sets(
        5,
        edges,
        tolerance=2e-11,
        feasibility_tolerance=ABSOLUTE_FEASIBILITY_TOLERANCE,
    )


def audit_one(m: int) -> dict[str, object]:
    N = m // 2
    a, c = parameters(N)
    seed = tuple(a if i < 4 and j < 4 else c for i, j in PAIRS)
    radius = 3 if N % 20 == 7 else 2
    states = ball(seed, radius)
    states.update(random_kicks(seed, count=24, maximum_moves=30, random_seed=0x5A17 + m))
    baseline = family_cost(N, a)
    best_improvement = -math.inf
    best = None
    failures = 0
    failure_weights = []
    active_counts: Counter[str] = Counter()
    for weights in states:
        try:
            solved = solve_graph(weights)
        except (ArithmeticError, ValueError, OSError):
            failures += 1
            failure_weights.append(list(weights))
            continue
        active_label = "".join(map(str, solved.active_edge_indices))
        active_counts[active_label] += 1
        improvement = baseline - solved.cost
        if improvement > best_improvement:
            floor_score = sum(math.floor(solved.x[i] * solved.x[j] + 1e-10) for i, j in PAIRS)
            best_improvement = improvement
            best = {
                "weights": list(weights),
                "cost": solved.cost,
                "improvement": improvement,
                "actual_floor_score_numerical": floor_score,
                "active_result": asdict(solved),
            }
    return {
        "M": m,
        "N": N,
        "a": a,
        "c": c,
        "radius": radius,
        "states": len(states),
        "solver_failures": failures,
        "solver_failure_weights": failure_weights,
        "best": best,
        "numerical_candidate": (
            best is not None and float(best["improvement"]) > NUMERICAL_IMPROVEMENT_TOLERANCE
        ),
        "active_support_counts": dict(active_counts),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument(
        "--output",
        type=Path,
        default=_ws.data_dir("results") / "fixed_n5_graph_stress.json",
    )
    args = parser.parse_args()
    targets = list(range(20, 1001, 2))
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for index, row in enumerate(executor.map(audit_one, targets, chunksize=1), 1):
            rows.append(row)
            if index % 25 == 0:
                print(f"processed {index}/{len(targets)}", flush=True)

    candidates = [row for row in rows if row["numerical_candidate"]]
    top = sorted(
        rows,
        key=lambda row: float(row["best"]["improvement"]) if row["best"] else -math.inf,
        reverse=True,
    )[:30]
    active_counts: Counter[str] = Counter()
    for row in rows:
        active_counts.update(row["active_support_counts"])
    digest_payload = "\n".join(
        f"{row['M']}|{row['states']}|{row['solver_failures']}|"
        f"{row['best']['improvement'] if row['best'] else 'none'}"
        for row in rows
    )
    failure_rows = [
        {"M": row["M"], "weights": weights}
        for row in rows
        for weights in row["solver_failure_weights"]
    ]
    result = {
        "scope": {
            "M_even_range": [20, 1000],
            "seed": "exact optimal four-plus-one family graph",
            "radius_two": "all targets, exhaustive up to vertex relabeling",
            "radius_three": "targets with N mod 20 = 7",
            "random_kicks_per_target": 24,
            "random_kick_maximum_moves": 30,
            "absolute_product_feasibility_tolerance": ABSOLUTE_FEASIBILITY_TOLERANCE,
            "active_support_solver": "all positive KKT supports of size <=5",
        },
        "targets": len(rows),
        "graph_states": sum(int(row["states"]) for row in rows),
        "solver_failures": sum(int(row["solver_failures"]) for row in rows),
        "solver_failure_rows": failure_rows,
        "numerical_candidates_above_2e-9": len(candidates),
        "numerical_candidate_rows": candidates,
        "largest_numerical_improvements": top,
        "active_support_counts": dict(active_counts),
        "digest_sha256": hashlib.sha256(digest_payload.encode()).hexdigest(),
        "status": (
            "Bounded non-symmetric fixed-graph stress test with absolute feasibility tolerance. "
            "Any numerical candidate still requires high-precision directed certification. "
            "Zero candidates would be negative evidence, not a global proof."
        ),
    }
    written = write_json_report(args.output, result)
    print(
        json.dumps(
            {
                "targets": result["targets"],
                "graph_states": result["graph_states"],
                "solver_failures": result["solver_failures"],
                "candidates": result["numerical_candidates_above_2e-9"],
                "output": str(written),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
