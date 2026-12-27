"""Exact-structure polishing for fixed-n=4 demand graphs with a swap symmetry.

If vertices 0 and 1 are interchangeable, the unique convex minimizer has
x0=x1=A.  Writing the remaining edge demands as

    A^2 >= a, A*C >= b, A*D >= e, C*D >= c,  b >= e,

reduces the four-variable problem to a one-dimensional piecewise convex
minimum.  The only possible stationary points and breakpoints are evaluated
with high-precision Decimal arithmetic.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
import json
from pathlib import Path
import re

PATTERN = re.compile(r"^common:d=(\d+):q=(\d+),(\d+),(\d+),(\d+)$")
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def _feasible_outward(
    a: int,
    b: int,
    e: int,
    c: int,
    A: Decimal,
    C: Decimal,
    D: Decimal,
    *,
    precision: int,
) -> tuple[Decimal, Decimal, Decimal, Decimal]:
    """Round coordinates outward until their finite-decimal rationals are feasible."""

    with localcontext() as context:
        context.prec = precision
        context.rounding = ROUND_CEILING
        A, C, D = +A, +C, +D
        for _ in range(32):
            exact_A, exact_C, exact_D = Fraction(A), Fraction(C), Fraction(D)
            if exact_A * exact_A < a:
                A = A.next_plus(context)
                continue
            if exact_A * exact_C < b:
                C = C.next_plus(context)
                continue
            if exact_A * exact_D < e:
                D = D.next_plus(context)
                continue
            if exact_C * exact_D < c:
                D = D.next_plus(context)
                continue
            cost = 2 * A + C + D
            return +cost, A, C, D
    raise ArithmeticError("could not outward-round the symmetric coordinates to feasibility")


def reduced_value(a: int, b: int, e: int, c: int, *, precision: int = 80):
    """Return a feasible outward-rounded (cost,A,C,D) for the symmetric graph."""
    if min(a, b, e, c) <= 0:
        raise ValueError("all four reduced demands must be positive")
    if b < e:
        cost, A, D, C = reduced_value(a, e, b, c, precision=precision)
        return cost, A, C, D

    with localcontext() as context:
        context.prec = precision + 16
        da, db, de, dc = map(Decimal, (a, b, e, c))
        root_a = da.sqrt()
        candidates = {
            root_a,
            ((db + de) / 2).sqrt(),
            (db * de / dc).sqrt(),
            db / dc.sqrt(),
            db / (2 * db + dc).sqrt(),
        }
        feasible_candidates = []
        for A in candidates:
            if A < root_a:
                A = root_a
            lower_c = db / A
            lower_d = de / A
            if lower_c * lower_d >= dc:
                C, D = lower_c, lower_d
            elif lower_c <= dc.sqrt():
                C = D = dc.sqrt()
            else:
                C, D = lower_c, dc / lower_c
            cost, A, C, D = _feasible_outward(a, b, e, c, A, C, D, precision=precision)
            exact_cost = 2 * Fraction(A) + Fraction(C) + Fraction(D)
            feasible_candidates.append((exact_cost, cost, A, C, D))
        best = min(feasible_candidates, key=lambda item: item[0])
        return best[1:]


def floor_matrix(parts: tuple[int, ...], denominator: int) -> list[list[int]]:
    matrix = [[0] * 4 for _ in range(4)]
    for i, j in EDGES:
        matrix[i][j] = matrix[j][i] = parts[i] * parts[j] // denominator
    return matrix


def symmetric_reductions(matrix: list[list[int]]):
    for u, v in EDGES:
        others = [vertex for vertex in range(4) if vertex not in (u, v)]
        k, ell = others
        if matrix[u][k] != matrix[v][k] or matrix[u][ell] != matrix[v][ell]:
            continue
        a = matrix[u][v]
        b = matrix[u][k]
        e = matrix[u][ell]
        c = matrix[k][ell]
        if min(a, b, e, c) > 0:
            yield (u, v, k, ell), (a, b, e, c)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--residue", type=int, default=4)
    args = parser.parse_args()

    with _ws.open_input(args.input, encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))

    output = []
    for row in rows:
        m = int(row["M"])
        if args.residue >= 0 and m % 6 != args.residue:
            continue
        match = PATTERN.match(row["construction"])
        if not match:
            continue
        denominator, *raw_parts = map(int, match.groups())
        parts = tuple(raw_parts)
        matrix = floor_matrix(parts, denominator)
        with localcontext() as context:
            context.prec = 80
            grid_cost = Decimal(sum(parts)) / Decimal(denominator).sqrt()
        best = None
        for vertices, demands in symmetric_reductions(matrix):
            cost, A, C, D = reduced_value(*demands)
            if best is None or cost < Decimal(best["cost"]):
                best = {
                    "vertices": vertices,
                    "demands": demands,
                    "cost": str(cost),
                    "coordinates_reduced_order": [str(A), str(A), str(C), str(D)],
                }
        if best is None:
            continue
        output.append(
            {
                "M": m,
                "construction_score": int(row["construction_score"]),
                "source": row["construction"],
                "grid_cost": str(grid_cost),
                "polished": best,
                "improvement": str(grid_cost - Decimal(best["cost"])),
            }
        )

    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", encoding="utf-8") as stream:
        for item in output:
            stream.write(json.dumps(item, ensure_ascii=False) + "\n")
    positive = [item for item in output if Decimal(item["improvement"]) > Decimal("1e-30")]
    summary = {
        "input": str(args.input),
        "output": str(args.output),
        "symmetric_candidates": len(output),
        "strict_improvements": len(positive),
        "maximum_improvement": str(
            max((Decimal(item["improvement"]) for item in positive), default=Decimal(0))
        ),
        "largest_improvements": sorted(
            positive, key=lambda item: Decimal(item["improvement"]), reverse=True
        )[:20],
        "status": "exact-structure fixed-graph polishing; not a global graph enumeration",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
