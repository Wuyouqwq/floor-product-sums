#!/usr/bin/env python3
"""Exact equality/KKT closure of the fixed-n=5 full graph scan for a selected profile."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import json
import math
import re
from pathlib import Path
from typing import Sequence

HERE = _ws.data_dir("verify")
PROFILE_MAXIMUM = 21

from math_ai.certificates.fixed_n4_full_enum_55_100_audit import Surd, ZERO, solve_linear_square
from math_ai.theory.fixed_n5_four_plus_one_certificate import optimal_parameters
from math_ai.theory.fixed_n5_report_io import write_json_report

EDGES = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
KEYS = ("w01", "w02", "w03", "w04", "w12", "w13", "w14", "w23", "w24", "w34")


def support4_cost(M: int) -> Surd:
    from math_ai.certificates.fixed_n4_full_enum_55_100_audit import closed_surd

    return closed_surd(M)[0]


def exact_candidate_cost(description: str, M: int) -> Surd:
    if description == "support4_closed_candidate":
        return support4_cost(M)
    match = re.fullmatch(r"common:d=(\d+):q=([0-9,]+)", description)
    if match:
        denominator = int(match.group(1))
        parts = tuple(map(int, match.group(2).split(",")))
        return Surd.sqrt_fraction(Fraction(1, denominator)).scale(sum(parts))
    match = re.fullmatch(r"mixed_(\d+)x(\d+):a=(\d+):b=(\d+)", description)
    if match:
        k, ell, a, b = map(int, match.groups())
        return Surd.sqrt_fraction(Fraction(a)).scale(k) + Surd.sqrt_fraction(Fraction(b)).scale(ell)
    match = re.fullmatch(r"same_(\d+)x(\d+):a=(\d+):c=(\d+)", description)
    if match:
        k, ell, a, c = map(int, match.groups())
        return Surd.sqrt_fraction(Fraction(a)).scale(Fraction(k * a + ell * c, a))
    raise ValueError(description)


def exact_kkt(weights: tuple[int, ...], vertices: tuple[int, ...], x: tuple[Surd, ...]) -> dict:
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
            for rows in combinations(range(n), size):
                square = [[incidence[row][column] for column in range(size)] for row in rows]
                lambdas = solve_linear_square(square, [x[vertices[row]] for row in rows])
                if lambdas is None or any(value.sign() < 0 for value in lambdas):
                    continue
                if all(
                    sum((lambdas[col] for col in range(size) if incidence[row][col]), ZERO)
                    == x[vertex]
                    for row, vertex in enumerate(vertices)
                ):
                    return {
                        "active_edges": [[edge[0], edge[1]] for edge in chosen],
                        "multipliers": [value.text() for value in lambdas],
                        "stationarity_exact": True,
                    }
    raise AssertionError((weights, vertices, [value.text() for value in x], active))


def infer_exact_vector(weights: tuple[int, ...], floats: list[float], target: Surd):
    if len(target.terms) != 1:
        raise AssertionError((target.text(), weights))
    sf, _ = target.terms[0]
    root = math.sqrt(sf)
    vertices = tuple(sorted({v for weight, edge in zip(weights, EDGES) if weight for v in edge}))
    assert len(vertices) == len(floats)
    x = [ZERO] * 5
    for vertex, value in zip(vertices, floats):
        coefficient = Fraction(value / root).limit_denominator(100_000)
        x[vertex] = Surd.from_terms({sf: coefficient})
    assert sum((x[vertex] for vertex in vertices), ZERO) == target
    for weight, (i, j) in zip(weights, EDGES):
        assert (x[i] * x[j] - Surd.rational(weight)).sign() >= 0
    kkt = exact_kkt(weights, vertices, tuple(x))
    actual_score = sum((x[i] * x[j]).floor() for i, j in EDGES)
    return tuple(x), actual_score, kkt


FULL_ENUM_CHUNKS = (
    (1, 20),
    (21, 21),
    (22, 23),
    (24, 25),
    (26, 27),
    (28, 29),
    (30, 31),
    (32, 33),
    (34, 35),
    (36, 37),
    (38, 39),
    (40, 41),
    (42, 43),
    (44, 45),
    (46, 47),
    (48, 49),
)


def load_rows(minimum: int, maximum: int) -> tuple[list[dict], list[dict]]:
    prune = []
    solved = []
    for lo, hi in FULL_ENUM_CHUNKS:
        if hi < minimum or lo > maximum:
            continue
        prune.extend(
            json.loads(
                _ws.read_text(HERE / f"fixed_n5_cut_prune_{lo}_{hi}.json", encoding="utf-8")
            )["rows"]
        )
        solved.extend(
            json.loads(
                _ws.read_text(
                    HERE / f"fixed_n5_cut_survivor_solve_{lo}_{hi}.json", encoding="utf-8"
                )
            )["rows"]
        )
    prune = [row for row in prune if minimum <= int(row["M"]) <= maximum]
    solved = [row for row in solved if minimum <= int(row["M"]) <= maximum]
    return sorted(prune, key=lambda row: int(row["M"])), sorted(
        solved, key=lambda row: int(row["M"])
    )


def _profile_maximum(value: str) -> int:
    match = re.fullmatch(r"(?:1-)?([0-9]+)", value)
    if not match:
        raise argparse.ArgumentTypeError("profile must be N or 1-N")
    return int(match.group(1))


def main(*, default_maximum: int = PROFILE_MAXIMUM, argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--max",
        "--maximum",
        dest="maximum",
        type=int,
        help="audit every integer-demand score from 1 through M (maximum available: 49)",
    )
    parser.add_argument(
        "--profile",
        type=_profile_maximum,
        help="explicit range profile, written as N or 1-N; cannot be combined with --max",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="optional report destination; defaults to fixed_n5_full_enum_1_N_audit.json",
    )
    args = parser.parse_args(argv)
    if args.maximum is not None and args.profile is not None:
        parser.error("choose either --max or --profile")
    maximum = args.maximum if args.maximum is not None else args.profile
    if maximum is None:
        maximum = default_maximum
    if not 2 <= maximum <= 49:
        parser.error("maximum must be in [2, 49]; M=49 is included to decide the M=48 step")

    prune, solved = load_rows(1, maximum)
    expected = set(range(1, maximum + 1))
    if {int(row["M"]) for row in prune} != expected:
        raise ValueError(f"prune input does not cover requested profile 1-{maximum}")
    if {int(row["M"]) for row in solved} != expected:
        raise ValueError(f"survivor input does not cover requested profile 1-{maximum}")
    prune_by_m = {int(row["M"]): row for row in prune}
    rows = []
    costs = {}
    for row in solved:
        M = int(row["M"])
        p = prune_by_m[M]
        target = exact_candidate_cost(p["candidate_description"], M)
        assert abs(target.decimal(140) - Decimal(p["U_130digit"])) < Decimal("1e-120")
        target_square = target * target
        assert len(target_square.terms) == 1 and target_square.terms[0][0] == 1
        square_fraction = target_square.terms[0][1]
        assert square_fraction // 4 == int(p["floor_U2_over_4"])
        supplied_upper = Fraction(int(p["u2_upper_numerator"]), int(p["u2_upper_denominator"]))
        assert supplied_upper > square_fraction
        certificates = []
        vector_keys = set()
        for candidate in row["equal_cost_candidates"]:
            weights = tuple(candidate["weights"])
            x, score, kkt = infer_exact_vector(
                weights, candidate["x_on_nonisolated_vertices_float"], target
            )
            vector_key = tuple(sorted(value.text() for value in x))
            vector_keys.add(vector_key)
            certificates.append(
                {
                    "weights": list(weights),
                    "x": [value.text() for value in x],
                    "cost_exact": target.text(),
                    "actual_floor_score": score,
                    "score_slack": score - M,
                    "vector_orbit_key": list(vector_key),
                    "kkt": kkt,
                }
            )
        costs[M] = target
        rows.append(
            {
                "M": M,
                "candidate_cost_exact": target.text(),
                "candidate_cost_square_exact": f"{square_fraction.numerator}/{square_fraction.denominator}",
                "labeled_compositions": p["labeled"],
                "labeled_survivors": p["labeled_survivors"],
                "canonical_survivors": p["canonical_survivors"],
                "equality_graph_orbits": len(certificates),
                "essential_vector_orbits": len(vector_keys),
                "minimum_strict_dual_margin": row[
                    "minimum_certified_dual_margin_among_non_equal_graphs"
                ],
                "equality_certificates": certificates,
            }
        )
    endpoints = []
    swallowed = []
    for M in range(1, maximum):
        comparison = (costs[M + 1] - costs[M]).sign()
        (endpoints if comparison > 0 else swallowed).append(M)
    even_family = []
    audited_by_m = {row["M"]: row for row in rows}
    for M in range(2, maximum, 2):
        try:
            a, c, label = optimal_parameters(M // 2)
        except ValueError:
            continue
        family = (
            Surd.sqrt_fraction(Fraction(a)).scale(Fraction(4 * a + c, a))
            if c
            else Surd.sqrt_fraction(Fraction(a)).scale(4)
        )
        root = Surd.sqrt_fraction(Fraction(a))
        tail = root.scale(Fraction(c, a)) if c else ZERO
        family_key = tuple(sorted([root.text()] * 4 + [tail.text()]))
        observed_keys = {
            tuple(cert["vector_orbit_key"]) for cert in audited_by_m[M]["equality_certificates"]
        }
        multiplicity = audited_by_m[M]["essential_vector_orbits"]
        even_family.append(
            {
                "M": M,
                "a": a,
                "c": c,
                "family_label": label,
                "matches_global_cost": family == costs[M],
                "family_vector_orbit_found": family_key in observed_keys,
                "global_essential_vector_multiplicity": multiplicity,
                "family_is_unique_global_vector": multiplicity == 1,
            }
        )
        assert family == costs[M]
        assert family_key in observed_keys
    strict_margins = [
        (Decimal(row["minimum_strict_dual_margin"]), row["M"])
        for row in rows
        if row["minimum_strict_dual_margin"] is not None
    ]
    weakest, weakest_m = min(strict_margins) if strict_margins else (None, None)
    output = {
        "range_fully_audited": [1, maximum],
        "endpoint_decision_upper_bound_inclusive": maximum - 1,
        "step_endpoints": endpoints,
        "swallowed_thresholds": swallowed,
        "all_even_M_through_boundary_are_actual_steps": all(
            M in endpoints for M in range(2, maximum, 2)
        ),
        "four_plus_one_global_matches_on_feasible_even_M": even_family,
        "total_labeled_compositions": sum(row["labeled_compositions"] for row in rows),
        "total_labeled_survivors": sum(row["labeled_survivors"] for row in rows),
        "total_canonical_survivors": sum(row["canonical_survivors"] for row in rows),
        "total_equality_graph_orbits": sum(row["equality_graph_orbits"] for row in rows),
        "total_essential_vector_orbits": sum(row["essential_vector_orbits"] for row in rows),
        "weakest_strict_dual_margin": str(weakest) if weakest is not None else None,
        "weakest_strict_dual_margin_M": weakest_m,
        "rows": rows,
        "status": f"complete fixed-n=5 integer-demand graph audit through M={maximum}; the last score decides the preceding step",
    }
    if maximum == 49:
        output["step_endpoints_certified_through_M48"] = endpoints
        output["swallowed_thresholds_through_M48"] = swallowed
        output["all_even_M_through_48_are_actual_steps"] = output[
            "all_even_M_through_boundary_are_actual_steps"
        ]
    out = args.output or HERE / f"fixed_n5_full_enum_1_{maximum}_audit.json"
    written = write_json_report(out, output)
    print(
        json.dumps(
            {key: value for key, value in output.items() if key != "rows"},
            ensure_ascii=False,
            indent=2,
        )
    )
    print(f"report_path={written}")


if __name__ == "__main__":
    main()
