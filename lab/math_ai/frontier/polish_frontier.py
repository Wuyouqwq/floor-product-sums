#!/usr/bin/env python3
"""Numerically polish common-denominator frontier demand graphs.

Equal numerator parts are compressed to vertex types.  The fixed demand graph
problem is solved in log coordinates with a Newton log-barrier.  When every
polished coordinate square is recognized as a small rational, the script emits
an exact radical construction and recomputes its floor score with integer
arithmetic.  Unrecognized numerical results are reported separately and are not
promoted to candidate bounds.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np


def floor_sqrt_fraction(value: Fraction) -> int:
    z = math.isqrt(value.numerator // value.denominator)
    while (z + 1) * (z + 1) * value.denominator <= value.numerator:
        z += 1
    while z * z * value.denominator > value.numerator:
        z -= 1
    return z


def barrier_polish(
    counts: np.ndarray, weights: list[tuple[int, int, int]], start: np.ndarray
) -> tuple[np.ndarray, float]:
    k = len(counts)
    matrix = np.zeros((len(weights), k), dtype=float)
    rhs = np.empty(len(weights), dtype=float)
    for row, (i, j, weight) in enumerate(weights):
        matrix[row, i] += 1.0
        matrix[row, j] += 1.0
        rhs[row] = math.log(weight)
    y = np.log(start) + 0.5
    for exponent in range(0, 25):
        mu = 10.0 ** (-exponent / 2.0)
        for _ in range(80):
            exp_y = np.exp(y)
            slack = matrix @ y - rhs
            if np.min(slack) <= 0:
                raise RuntimeError("barrier iterate left the feasible interior")
            inv = 1.0 / slack
            gradient = counts * exp_y - mu * (matrix.T @ inv)
            hessian = np.diag(counts * exp_y) + mu * (matrix.T * (inv * inv)) @ matrix
            direction = np.linalg.solve(hessian, -gradient)
            decrement = -float(gradient @ direction)
            if decrement < 1e-24:
                break
            old_value = float(counts @ exp_y - mu * np.log(slack).sum())
            step = 1.0
            while step > 1e-14:
                trial = y + step * direction
                trial_slack = matrix @ trial - rhs
                if np.min(trial_slack) > 0:
                    trial_value = float(counts @ np.exp(trial) - mu * np.log(trial_slack).sum())
                    if trial_value <= old_value + 1e-4 * step * float(gradient @ direction):
                        y = trial
                        break
                step *= 0.5
            if step <= 1e-14:
                break
    x = np.exp(y)
    min_ratio = min((x[i] * x[j]) / weight for i, j, weight in weights)
    return x, min_ratio


def recognize_squares(
    x: np.ndarray, max_denominator: int, tolerance: float
) -> list[Fraction] | None:
    result = []
    for value in x:
        square = value * value
        rational = Fraction(float(square)).limit_denominator(max_denominator)
        if abs(float(rational) - square) > tolerance * max(1.0, square):
            return None
        result.append(rational)
    return result


def exact_score(counts: list[int], squares: list[Fraction]) -> tuple[int, list[list[int]]]:
    score = 0
    type_weights = []
    for i, (count_i, square_i) in enumerate(zip(counts, squares, strict=True)):
        if count_i >= 2:
            weight = floor_sqrt_fraction(square_i * square_i)
            score += weight * count_i * (count_i - 1) // 2
            type_weights.append([i, i, weight])
        for j in range(i + 1, len(counts)):
            weight = floor_sqrt_fraction(square_i * squares[j])
            score += weight * count_i * counts[j]
            type_weights.append([i, j, weight])
    return score, type_weights


def decimal_cost(counts: list[int], squares: list[Fraction]) -> Decimal:
    return sum(
        Decimal(count) * (Decimal(square.numerator) / Decimal(square.denominator)).sqrt()
        for count, square in zip(counts, squares, strict=True)
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--frontier", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--precision", type=int, default=100)
    parser.add_argument("--max-square-denominator", type=int, default=100_000)
    parser.add_argument("--recognition-tolerance", type=float, default=2e-7)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)

    promoted = []
    unrecognized = []
    processed = 0
    with _ws.open_input(args.frontier, encoding="utf-8") as handle:
        for line in handle:
            row = json.loads(line)
            construction = row["construction"]
            if "parts" not in construction or "denominator" not in construction:
                continue
            parts = list(map(int, construction["parts"]))
            d = int(construction["denominator"])
            counter = Counter(parts)
            values = sorted(counter, reverse=True)
            counts = [counter[value] for value in values]
            if len(values) == 1:
                continue
            weights: list[tuple[int, int, int]] = []
            for i, q in enumerate(values):
                if counts[i] >= 2:
                    weight = q * q // d
                    if weight:
                        weights.append((i, i, weight))
                for j in range(i + 1, len(values)):
                    weight = q * values[j] // d
                    if weight:
                        weights.append((i, j, weight))
            if not weights:
                continue
            processed += 1
            start = np.array(values, dtype=float) / math.sqrt(d)
            try:
                polished, min_ratio = barrier_polish(np.array(counts, dtype=float), weights, start)
            except (RuntimeError, np.linalg.LinAlgError, FloatingPointError) as error:
                unrecognized.append({"source": row, "error": str(error)})
                continue
            squares = recognize_squares(
                polished, args.max_square_denominator, args.recognition_tolerance
            )
            if squares is None:
                unrecognized.append(
                    {
                        "source_step": row.get("step_m"),
                        "source_score": row["score"],
                        "d": d,
                        "parts": parts,
                        "numeric_coordinates": polished.tolist(),
                        "min_constraint_ratio": min_ratio,
                    }
                )
                continue
            # Verify the recognized exact point satisfies every original demand constraint.
            valid = all(
                floor_sqrt_fraction(squares[i] * squares[j]) >= weight for i, j, weight in weights
            )
            if not valid:
                unrecognized.append(
                    {
                        "source_step": row.get("step_m"),
                        "error": "recognized rational squares violate a demand edge",
                        "recognized_squares": [str(value) for value in squares],
                    }
                )
                continue
            score, type_weights = exact_score(counts, squares)
            cost = decimal_cost(counts, squares)
            original_cost = Decimal(int(construction["parts"] and sum(parts))) / Decimal(d).sqrt()
            if cost >= original_cost - Decimal("1e-30"):
                continue
            promoted.append(
                {
                    "source_range_start": row.get("range_start"),
                    "source_step_m": row.get("step_m"),
                    "source_score": row["score"],
                    "score": score,
                    "original_cost_decimal": format(original_cost, "f"),
                    "cost_decimal": format(cost, "f"),
                    "cost_expression": "+".join(
                        f"{count}*sqrt({square.numerator}/{square.denominator})"
                        for count, square in zip(counts, squares, strict=True)
                    ),
                    "construction": {
                        "kind": "recognized_polished_graph",
                        "types": [
                            {
                                "multiplicity": count,
                                "coordinate_square": {
                                    "numerator": square.numerator,
                                    "denominator": square.denominator,
                                },
                            }
                            for count, square in zip(counts, squares, strict=True)
                        ],
                        "type_floor_weights": type_weights,
                        "raw_demand_type_edges": [[i, j, weight] for i, j, weight in weights],
                        "source_common_denominator": {"d": d, "parts": parts},
                    },
                    "method": "log_barrier_polish+rational_square_recognition",
                    "recognition_tolerance": args.recognition_tolerance,
                    "comparison_precision_digits": args.precision,
                }
            )

    with _ws.output_path(args.out).open("w", encoding="utf-8", newline="\n") as handle:
        for row in promoted:
            handle.write(json.dumps(row, ensure_ascii=False, separators=(",", ":")) + "\n")
    unrecognized_path = args.out.with_name(args.out.stem + "_unrecognized.jsonl")
    with _ws.output_path(unrecognized_path).open("w", encoding="utf-8", newline="\n") as handle:
        for row in unrecognized:
            handle.write(json.dumps(row, ensure_ascii=False, separators=(",", ":")) + "\n")
    summary = {
        "frontier": str(args.frontier.resolve()),
        "processed_nonhomogeneous_graphs": processed,
        "recognized_strict_improvements": len(promoted),
        "unrecognized_or_failed": len(unrecognized),
        "warning": "Only rational-square-recognized points are promoted; optimality of the source demand graph is numerical until separately certified.",
    }
    _ws.output_path(args.out.with_name(args.out.stem + "_summary.json")).write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
