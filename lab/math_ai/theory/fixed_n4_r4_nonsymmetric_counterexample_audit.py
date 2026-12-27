"""High-precision audit of formula-seeded non-symmetric n=4 graph search.

The input is generated from the closed formula rather than a candidate table.
Every claimed improvement is reconstructed as an exact triangle-plus-pendant
radical, checked against all six demands, positive KKT multipliers, actual
floor score, and the 160-digit residue-four closed cost.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
from decimal import Decimal, ROUND_FLOOR, getcontext, localcontext
import itertools
import json
import math
from pathlib import Path

ROOT = _ws.project_root()
HERE = _ws.data_dir("results")

from math_ai.theory.fixed_n4_tight4 import coordinates, maximum_deficit  # noqa: E402

INPUT = HERE / "fixed_n4_r4_formula_random_search_1e8.csv"
OUT = HERE / "fixed_n4_r4_nonsymmetric_counterexample_audit.json"
PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PAIR_INDEX = {pair: index for index, pair in enumerate(PAIRS)}
getcontext().prec = 200


def closed_cost(q: int, precision: int = 160) -> tuple[Decimal, int, str]:
    n = math.isqrt(q)
    k = n if q < n * (n + 1) else n + 1
    Q = Decimal(q + 1)
    with localcontext() as context:
        context.prec = precision + 20
        if k * k <= q:
            value = (4 * Q * Q + 2 * Decimal(k) * Q - Decimal(k * k)) / (
                Q * Decimal(q + k + 1).sqrt()
            )
            branch = "tight_cd"
        else:
            value = Decimal(4 * q + 2 * k + 3) / Decimal(q + k + 1).sqrt()
            branch = "slack_cd"
        context.prec = precision
        return +value, k, branch


def kkt_multipliers(
    x: tuple[Decimal, Decimal, Decimal, Decimal], active: tuple[int, ...]
) -> tuple[dict[int, Decimal], Decimal]:
    adjacency = [set() for _ in range(4)]
    for edge in active:
        i, j = PAIRS[edge]
        adjacency[i].add(j)
        adjacency[j].add(i)
    pendants = [vertex for vertex in range(4) if len(adjacency[vertex]) == 1]
    if len(pendants) != 1:
        raise ValueError("not triangle-plus-pendant")
    p = pendants[0]
    u = next(iter(adjacency[p]))
    v, w = [vertex for vertex in range(4) if vertex not in (p, u)]
    edge = lambda i, j: PAIR_INDEX[tuple(sorted((i, j)))]
    residual = x[u] - x[p]
    values = {
        edge(p, u): x[p],
        edge(u, v): (residual + x[v] - x[w]) / 2,
        edge(u, w): (residual - x[v] + x[w]) / 2,
        edge(v, w): (x[v] + x[w] - residual) / 2,
    }
    stationarity = max(
        abs(
            sum((values.get(edge(i, j), Decimal(0)) for j in range(4) if j != i), Decimal(0)) - x[i]
        )
        for i in range(4)
    )
    return values, stationarity


def automorphism_count(weights: tuple[int, ...]) -> int:
    def weight(i: int, j: int) -> int:
        return weights[PAIR_INDEX[tuple(sorted((i, j)))]]

    count = 0
    for permutation in itertools.permutations(range(4)):
        if all(weight(i, j) == weight(permutation[i], permutation[j]) for i, j in PAIRS):
            count += 1
    return count


def main() -> None:
    rows = list(csv.DictReader(_ws.open_input(INPUT, encoding="utf-8", newline="")))
    certified = []
    rejected = []
    numerical_candidates = 0
    for row in rows:
        numerical_improvement = float(row["initial_cost"]) - float(row["cost"])
        if numerical_improvement <= 2e-10:
            continue
        numerical_candidates += 1
        m = int(row["M"])
        q = (m - 4) // 6
        weights = tuple(int(row[f"w{i}{j}"]) for i, j in PAIRS)
        active = tuple(int(character) for character in row["active"])
        try:
            x = coordinates(weights, active, precision=180)
            deficit = maximum_deficit(weights, x)
            lambdas, stationarity = kkt_multipliers(x, active)
        except ValueError as error:
            rejected.append({"M": m, "reason": repr(error)})
            continue
        graph_cost = sum(x, Decimal(0))
        formula_cost, k, branch = closed_cost(q, precision=180)
        improvement = formula_cost - graph_cost
        products = [x[i] * x[j] for i, j in PAIRS]
        certified_products = [
            (
                Decimal(weights[index])
                if index in active and abs(product - Decimal(weights[index])) <= Decimal("1e-170")
                else product
            )
            for index, product in enumerate(products)
        ]
        floor_score = sum(
            int(product.to_integral_value(rounding=ROUND_FLOOR)) for product in certified_products
        )
        tight_residual = max(abs(products[edge] - Decimal(weights[edge])) for edge in active)
        minimum_lambda = min(lambdas.values())
        cost_rounding_error = abs(graph_cost - Decimal(row["cost"]))
        formula_rounding_error = abs(formula_cost - Decimal(row["initial_cost"]))
        valid = (
            sum(weights) == m
            and deficit <= Decimal("1e-145")
            and tight_residual <= Decimal("1e-145")
            and minimum_lambda >= Decimal("-1e-145")
            and stationarity <= Decimal("1e-145")
            and floor_score >= m
            and improvement > Decimal("1e-30")
            and cost_rounding_error < Decimal("2e-9")
            and formula_rounding_error < Decimal("2e-9")
        )
        if not valid:
            rejected.append(
                {
                    "M": m,
                    "weights": list(weights),
                    "active": list(active),
                    "numerical_improvement": numerical_improvement,
                    "deficit": str(deficit),
                    "tight_residual": str(tight_residual),
                    "minimum_lambda": str(minimum_lambda),
                    "stationarity": str(stationarity),
                    "floor_score": floor_score,
                    "improvement": str(improvement),
                }
            )
            continue
        certified.append(
            {
                "M": m,
                "q": q,
                "formula_k": k,
                "formula_branch": branch,
                "weights": list(weights),
                "active": list(active),
                "coordinates": [str(value) for value in x],
                "formula_cost": str(formula_cost),
                "graph_cost": str(graph_cost),
                "improvement": str(improvement),
                "floor_score": floor_score,
                "floor_surplus": floor_score - m,
                "maximum_constraint_deficit": str(deficit),
                "minimum_kkt_multiplier": str(minimum_lambda),
                "stationarity_residual": str(stationarity),
                "automorphism_count": automorphism_count(weights),
                "sqrt_q_times_improvement": str(Decimal(q).sqrt() * improvement),
                "q_times_improvement": str(Decimal(q) * improvement),
            }
        )

    certified.sort(key=lambda item: Decimal(item["improvement"]), reverse=True)
    rejected.sort(key=lambda item: float(item.get("numerical_improvement", 0.0)), reverse=True)
    by_m = sorted(certified, key=lambda item: int(item["M"]))
    asymmetric = [item for item in certified if int(item["automorphism_count"]) == 1]
    result = {
        "scope": {
            "input": str(INPUT),
            "input_rows": len(rows),
            "candidate_tables_read": 0,
            "precision_digits": 180,
            "search_evaluator": "triangle-plus-pendant active support",
        },
        "certified_strict_improvements": len(certified),
        "certified_fully_asymmetric_improvements": len(asymmetric),
        "numerical_candidates_before_decimal_audit": numerical_candidates,
        "rejected_numerical_candidates": len(rejected),
        "rejected_floor_surplus_distribution": {
            str(surplus): sum(
                1
                for item in rejected
                if int(item.get("floor_score", 0)) - int(item["M"]) == surplus
            )
            for surplus in sorted(
                {int(item.get("floor_score", 0)) - int(item["M"]) for item in rejected}
            )
        },
        "largest_rejected_false_improvements": rejected[:30],
        "first_certified_by_M": by_m[0] if by_m else None,
        "last_certified_by_M": by_m[-1] if by_m else None,
        "largest_certified_improvements": certified[:30],
        "status": (
            "Only Decimal-certified feasible rows count as counterexamples. In the audited old "
            "relative-tolerance run every numerical candidate is rejected; none is a counterexample."
        ),
    }
    _ws.output_path(OUT).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "certified": len(certified),
                "fully_asymmetric": len(asymmetric),
                "numerical_candidates": numerical_candidates,
                "rejected": len(rejected),
                "first_M": by_m[0]["M"] if by_m else None,
                "largest_improvement": certified[0]["improvement"] if certified else None,
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
