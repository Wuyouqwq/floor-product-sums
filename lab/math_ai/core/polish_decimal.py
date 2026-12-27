"""Arbitrary-precision companion to :mod:`polish`.

This uses Python's Decimal arithmetic for independent high-precision checks of
fixed-graph candidates.  It is deliberately slower than the float solver and
is meant for short-listed frontier points and close competitors.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext
from typing import Iterable

from math_ai.core.polish import Edge


@dataclass(frozen=True, slots=True)
class DecimalPolishResult:
    x: tuple[Decimal, ...]
    lambdas: tuple[Decimal, ...]
    dual_value: Decimal
    feasible_cost: Decimal
    raw_cost: Decimal
    scale_to_feasible: Decimal
    max_kkt_residual: Decimal
    sweeps: int
    converged: bool
    precision: int


def polish_graph_decimal(
    n: int,
    edges: Iterable[Edge],
    *,
    precision: int = 80,
    tolerance_digits: int | None = None,
    max_sweeps: int = 500_000,
) -> DecimalPolishResult:
    edge_list = tuple(edges)
    if n <= 0 or not edge_list:
        raise ValueError("a non-empty graph is required")
    degrees = [0] * n
    seen: set[tuple[int, int]] = set()
    for edge in edge_list:
        if edge.j >= n or (edge.i, edge.j) in seen:
            raise ValueError("invalid or duplicate edge")
        seen.add((edge.i, edge.j))
        degrees[edge.i] += 1
        degrees[edge.j] += 1
    if any(d == 0 for d in degrees):
        raise ValueError("remove isolated vertices before polishing")

    if tolerance_digits is None:
        tolerance_digits = max(20, precision - 18)

    with localcontext() as ctx:
        ctx.prec = precision + 12
        zero = Decimal(0)
        one = Decimal(1)
        four = Decimal(4)
        tolerance = Decimal(10) ** (-tolerance_digits)

        lambdas = [
            Decimal(edge.weight).sqrt() / Decimal(max(degrees[edge.i], degrees[edge.j]))
            for edge in edge_list
        ]
        s = [zero for _ in range(n)]
        for value, edge in zip(lambdas, edge_list):
            s[edge.i] += value
            s[edge.j] += value

        converged = False
        sweep = 0
        for sweep in range(1, max_sweeps + 1):
            max_change = zero
            for k, edge in enumerate(edge_list):
                old = lambdas[k]
                base_i = max(zero, s[edge.i] - old)
                base_j = max(zero, s[edge.j] - old)
                discriminant = (base_i - base_j) ** 2 + four * Decimal(edge.weight)
                new = (discriminant.sqrt() - base_i - base_j) / Decimal(2)
                new = max(zero, new)
                delta = new - old
                if delta:
                    lambdas[k] = new
                    s[edge.i] += delta
                    s[edge.j] += delta
                    relative = abs(delta) / max(one, new, old)
                    max_change = max(max_change, relative)
            if max_change <= tolerance:
                converged = True
                break

        worst_ratio = one
        max_residual = zero
        for value, edge in zip(lambdas, edge_list):
            product = s[edge.i] * s[edge.j]
            ratio = Decimal(edge.weight) / product
            worst_ratio = max(worst_ratio, ratio)
            if value > tolerance:
                residual = abs(product / Decimal(edge.weight) - one)
            else:
                residual = max(zero, ratio - one)
            max_residual = max(max_residual, residual)

        scale = worst_ratio.sqrt()
        feasible = tuple(scale * value for value in s)
        raw_cost = sum(s, zero)
        feasible_cost = sum(feasible, zero)

        dual_value = zero
        for value, edge in zip(lambdas, edge_list):
            if value:
                dual_value += value * Decimal(edge.weight).ln()
        for value in s:
            dual_value += value - value * value.ln()

        # Round returned values to the requested public precision.
        ctx.prec = precision
        return DecimalPolishResult(
            x=tuple(+value for value in feasible),
            lambdas=tuple(+value for value in lambdas),
            dual_value=+dual_value,
            feasible_cost=+feasible_cost,
            raw_cost=+raw_cost,
            scale_to_feasible=+scale,
            max_kkt_residual=+max_residual,
            sweeps=sweep,
            converged=converged,
            precision=precision,
        )
