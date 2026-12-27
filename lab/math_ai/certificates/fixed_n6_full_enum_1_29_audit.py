#!/usr/bin/env python3
"""Exact equality closure for fixed n=6 through M=29, with M=30 derived."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path

HERE = _ws.data_dir("verify")

from math_ai.core.polish import Edge, polish_graph
from math_ai.certificates.fixed_n4_full_enum_55_100_audit import Surd, ZERO, solve_linear_square

EDGES = tuple(combinations(range(6), 2))
KEYS = tuple(f"w{i}{j}" for i, j in EDGES)
TARGET_SQUARES = {
    1: Fraction(4),
    2: Fraction(8),
    3: Fraction(9),
    4: Fraction(25, 2),
    5: Fraction(16),
    6: Fraction(16),
    7: Fraction(64, 3),
    8: Fraction(24),
    9: Fraction(49, 2),
    10: Fraction(25),
    11: Fraction(32),
    12: Fraction(32),
    13: Fraction(36),
    14: Fraction(36),
    15: Fraction(36),
    16: Fraction(81, 2),
    17: Fraction(48),
    18: Fraction(48),
    19: Fraction(49),
    20: Fraction(49),
    21: Fraction(225, 4),
    22: Fraction(169, 3),
    23: Fraction(121, 2),
    24: Fraction(121, 2),
    25: Fraction(121, 2),
    26: Fraction(64),
    27: Fraction(841, 12),
    28: Fraction(72),
    29: Fraction(72),
    30: Fraction(72),
}


def exact_kkt(weights: tuple[int, ...], x: tuple[Surd, ...]) -> dict[str, object]:
    vertices = tuple(index for index, value in enumerate(x) if value != ZERO)
    local_edges = [(i, j, weight) for weight, (i, j) in zip(weights, EDGES) if weight]
    products = {(i, j): x[i] * x[j] for i, j, _ in local_edges}
    active = [
        (i, j, weight) for i, j, weight in local_edges if products[(i, j)] == Surd.rational(weight)
    ]
    n = len(vertices)
    for size in range(1, min(n, len(active)) + 1):
        for chosen in combinations(active, size):
            incidence = [
                [Fraction(int(vertex in edge[:2])) for edge in chosen] for vertex in vertices
            ]
            for selected_rows in combinations(range(n), size):
                square = [
                    [incidence[row][column] for column in range(size)] for row in selected_rows
                ]
                lambdas = solve_linear_square(square, [x[vertices[row]] for row in selected_rows])
                if lambdas is None or any(value.sign() < 0 for value in lambdas):
                    continue
                if all(
                    sum(
                        (lambdas[column] for column in range(size) if incidence[row][column]),
                        ZERO,
                    )
                    == x[vertex]
                    for row, vertex in enumerate(vertices)
                ):
                    return {
                        "active_edges": [[edge[0], edge[1]] for edge in chosen],
                        "multipliers": [value.text() for value in lambdas],
                        "stationarity_exact": True,
                    }
    raise AssertionError((weights, [value.text() for value in x], active))


def infer_exact_vector(
    weights: tuple[int, ...],
    vertices: list[int],
    floats: list[float],
    target: Surd,
) -> tuple[tuple[Surd, ...], int, dict[str, object]]:
    assert len(target.terms) == 1
    square_free, _ = target.terms[0]
    root = math.sqrt(square_free)
    x = [ZERO] * 6
    for vertex, value in zip(vertices, floats):
        coefficient = Fraction(value / root).limit_denominator(1_000_000)
        x[vertex] = Surd.from_terms({square_free: coefficient})
    assert sum(x, ZERO) == target
    for weight, (i, j) in zip(weights, EDGES):
        assert (x[i] * x[j] - Surd.rational(weight)).sign() >= 0
    actual_score = sum((x[i] * x[j]).floor() for i, j in EDGES)
    return tuple(x), actual_score, exact_kkt(weights, tuple(x))


def solve(weights: tuple[int, ...]):
    vertices = sorted({vertex for weight, edge in zip(weights, EDGES) if weight for vertex in edge})
    relabel = {old: new for new, old in enumerate(vertices)}
    edges = [
        Edge(relabel[i], relabel[j], weight) for weight, (i, j) in zip(weights, EDGES) if weight
    ]
    result = polish_graph(len(vertices), edges, tolerance=2e-14, max_sweeps=100_000)
    assert result.converged
    return vertices, edges, result


def decimal_of_fraction(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def rigorous_dual_lower(edges: list[Edge], lambdas_float: list[float]) -> Decimal:
    # Rationalized nonnegative multipliers remain dual feasible.  Decimal.ln
    # is correctly rounded.  At precision 120, fewer than 100 elementary
    # operations of magnitude below 100 have total rounding error far below
    # 1e-100; subtracting 1e-90 is therefore a conservative directed bound.
    lambdas = [
        max(Fraction(0), Fraction(value).limit_denominator(10**12)) for value in lambdas_float
    ]
    vertex_count = 1 + max(max(edge.i, edge.j) for edge in edges)
    sums = [Fraction(0) for _ in range(vertex_count)]
    for value, edge in zip(lambdas, edges):
        sums[edge.i] += value
        sums[edge.j] += value
    assert all(value > 0 for value in sums)
    with localcontext() as context:
        context.prec = 120
        dual = Decimal(0)
        for value, edge in zip(lambdas, edges):
            coefficient = decimal_of_fraction(value)
            dual += coefficient * Decimal(edge.weight).ln()
        for value in sums:
            coefficient = decimal_of_fraction(value)
            dual += coefficient * (Decimal(1) - coefficient.ln())
        return dual - Decimal("1e-90")


def load_prune_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for lo, hi in (
        (1, 10),
        (11, 15),
        (16, 20),
        (21, 21),
        (22, 22),
        (23, 23),
        (24, 24),
        (25, 25),
        (26, 26),
        (27, 27),
        (28, 28),
        (29, 29),
    ):
        payload = json.loads(
            _ws.read_text(HERE / f"fixed_n6_cut_prune_{lo}_{hi}.json", encoding="utf-8")
        )
        rows.extend(payload["rows"])
    return sorted(rows, key=lambda row: int(row["M"]))


def main() -> None:
    prune_rows = load_prune_rows()
    assert [int(row["M"]) for row in prune_rows] == list(range(1, 30))
    output_rows = []
    costs: dict[int, Surd] = {}
    global_minimum_strict_margin: Decimal | None = None

    for prune in prune_rows:
        m = int(prune["M"])
        target_square = TARGET_SQUARES[m]
        target = Surd.sqrt_fraction(target_square)
        costs[m] = target
        embedded_upper = Fraction(*prune["upper_bound_square"])
        assert target_square <= embedded_upper
        equality_certificates = []
        vector_orbits: dict[tuple[str, ...], int] = {}
        strict_graphs = 0
        minimum_margin: Decimal | None = None

        with _ws.open_input(Path(prune["survivor_csv"]), encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                weights = tuple(int(raw[key]) for key in KEYS)
                vertices, edges, result = solve(weights)
                if abs(result.feasible_cost**2 - float(target_square)) < 1e-8:
                    x, actual_score, kkt = infer_exact_vector(
                        weights, vertices, list(result.x), target
                    )
                    vector_key = tuple(sorted(value.text() for value in x))
                    vector_orbits[vector_key] = actual_score
                    equality_certificates.append(
                        {
                            "weights": list(weights),
                            "x": [value.text() for value in x],
                            "actual_floor_score": actual_score,
                            "score_slack": actual_score - m,
                            "vector_orbit_key": list(vector_key),
                            "kkt": kkt,
                        }
                    )
                else:
                    lower = rigorous_dual_lower(edges, list(result.lambdas))
                    target_decimal = target.decimal(150)
                    margin = lower - target_decimal
                    assert margin > Decimal("1e-20"), (m, weights, margin)
                    minimum_margin = (
                        margin if minimum_margin is None else min(minimum_margin, margin)
                    )
                    strict_graphs += 1

        assert equality_certificates
        assert any(score == m for score in vector_orbits.values())
        if minimum_margin is not None:
            global_minimum_strict_margin = (
                minimum_margin
                if global_minimum_strict_margin is None
                else min(global_minimum_strict_margin, minimum_margin)
            )
        output_rows.append(
            {
                "M": m,
                "global_cost_exact": target.text(),
                "global_cost_square_exact": (
                    f"{target_square.numerator}/{target_square.denominator}"
                ),
                "embedded_n5_upper_square": (
                    f"{embedded_upper.numerator}/{embedded_upper.denominator}"
                ),
                "canonical_survivors": int(prune["canonical_survivors"]),
                "strictly_separated_graph_orbits": strict_graphs,
                "equality_graph_orbits": len(equality_certificates),
                "essential_vector_orbits": len(vector_orbits),
                "essential_vector_score_distribution": dict(
                    sorted(Counter(vector_orbits.values()).items())
                ),
                "minimum_rigorous_dual_cost_margin": (
                    None if minimum_margin is None else str(minimum_margin)
                ),
                "equality_certificates": equality_certificates,
            }
        )

    # The complete M=28 equality census contains a score-30 vector at cost
    # sqrt(72).  Monotonicity and g6(28)=sqrt(72) therefore determine M=30
    # without a separate total-demand-30 graph scan.
    row28 = next(row for row in output_rows if row["M"] == 28)
    score30_keys = {
        tuple(certificate["vector_orbit_key"])
        for certificate in row28["equality_certificates"]
        if certificate["actual_floor_score"] == 30
    }
    assert score30_keys
    costs[30] = Surd.sqrt_fraction(TARGET_SQUARES[30])

    steps = []
    platforms = []
    for m in range(1, 30):
        if (costs[m + 1] - costs[m]).sign() > 0:
            steps.append(m)
        else:
            platforms.append(m)
    result = {
        "range_fully_audited": [1, 29],
        "derived_global_cost_extension": {
            "M": 30,
            "global_cost_square_exact": "72/1",
            "essential_vector_orbits_complete": len(score30_keys),
            "reason": "filter the complete M=28 equality census to actual score at least 30",
        },
        "step_status_certified_through_M29": {
            "actual_steps": steps,
            "platforms": platforms,
        },
        "every_M_1_30_has_global_exact_score_optimum": True,
        "platform_exact_predecessors": {
            str(row["M"]): row["essential_vector_score_distribution"]
            for row in output_rows
            if row["M"] in platforms
        },
        "total_labeled_compositions": sum(int(row["labeled"]) for row in prune_rows),
        "total_canonical_survivors": sum(int(row["canonical_survivors"]) for row in prune_rows),
        "global_minimum_rigorous_dual_cost_margin": str(global_minimum_strict_margin),
        "proof_boundary": (
            "exhaustive total-demand enumeration; exact safe cut/partition pruning; "
            "S6 graph isomorphism reduction; exact equality reconstruction and KKT; "
            "rational feasible multipliers with directed Decimal log error bound for strict graphs"
        ),
        "rows": output_rows,
    }
    path = HERE / "fixed_n6_full_enum_1_29_audit.json"
    _ws.output_path(path).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "range_fully_audited",
                    "derived_global_cost_extension",
                    "step_status_certified_through_M29",
                    "every_M_1_30_has_global_exact_score_optimum",
                    "platform_exact_predecessors",
                    "total_labeled_compositions",
                    "total_canonical_survivors",
                    "global_minimum_rigorous_dual_cost_margin",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
