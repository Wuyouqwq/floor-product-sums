"""Exact search for the fixed-three-variable inverse problem.

For edge demands ``a>=b>=c>=0`` on a triangle, the fixed-graph optimum has
an exact rational squared cost.  This script checks whether the most balanced
integer triple minimizes that cost for every total demand in a range.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from fractions import Fraction
from pathlib import Path


def tau_squared(a: int, b: int, c: int) -> Fraction:
    if min(a, b, c) < 0 or not (a >= b >= c):
        raise ValueError("expected a>=b>=c>=0")
    if a == 0:
        return Fraction(0)
    if c == 0:
        return Fraction(4 * (a + b))
    # All three constraints carry nonnegative KKT multipliers iff
    # c >= ab/(a+b).  Otherwise the c-edge is slack at the two-edge star.
    if c * (a + b) < a * b:
        return Fraction(4 * (a + b))
    denominator = a * b * c
    numerator = 2 * (a + b + c) * denominator + a * a * b * b + a * a * c * c + b * b * c * c
    return Fraction(numerator, denominator)


def balanced_triple(total: int) -> tuple[int, int, int]:
    q, remainder = divmod(total, 3)
    if remainder == 0:
        return q, q, q
    if remainder == 1:
        return q + 1, q, q
    return q + 1, q + 1, q


def scan(maximum: int) -> dict[str, object]:
    counterexamples = []
    ties = []
    for total in range(1, maximum + 1):
        balanced = balanced_triple(total)
        expected = tau_squared(*balanced)
        best = expected
        minimizers: list[tuple[int, int, int]] = []
        for c in range(0, total // 3 + 1):
            for b in range(c, (total - c) // 2 + 1):
                a = total - b - c
                value = tau_squared(a, b, c)
                if value < best:
                    best = value
                    minimizers = [(a, b, c)]
                elif value == best:
                    minimizers.append((a, b, c))
        minimizers = sorted(set(minimizers))
        if best < expected:
            counterexamples.append(
                {
                    "M": total,
                    "balanced": balanced,
                    "balanced_tau_squared": str(expected),
                    "best_tau_squared": str(best),
                    "minimizers": minimizers,
                }
            )
        elif minimizers != [balanced]:
            ties.append({"M": total, "tau_squared": str(best), "minimizers": minimizers})
    return {
        "maximum_M": maximum,
        "counterexample_count": len(counterexamples),
        "counterexamples": counterexamples,
        "nonunique_weight_minimum_count": len(ties),
        "nonunique_weight_minima": ties,
        "conjecture": "balanced integer edge demands minimize fixed-n=3 threshold cost",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max", type=int, default=500)
    parser.add_argument(
        "--out",
        type=Path,
        default=_ws.data_dir("results") / "fixed_n3_scan.json",
    )
    args = parser.parse_args()
    result = scan(args.max)
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                key: result[key]
                for key in ("maximum_M", "counterexample_count", "nonunique_weight_minimum_count")
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
