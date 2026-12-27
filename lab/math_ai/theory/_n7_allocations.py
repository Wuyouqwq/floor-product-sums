"""Numerical search and exact rationalization for graph edge allocations.

The routines are parameterized by a particular finite weighted graph and its
unit-baseline vertices. They supply a lower-bound certificate for that input;
they do not classify which graphs arise in any n=7 layer.
"""

from __future__ import annotations

from fractions import Fraction
import math


def _validate_problem(
    vertex_count: int,
    edges: list[tuple[int, int, int]],
    has_unit_baseline: tuple[bool, ...],
) -> None:
    if vertex_count < 0 or len(has_unit_baseline) != vertex_count:
        raise ValueError("baseline flags must match a nonnegative vertex count")
    for u, v, threshold in edges:
        if not (0 <= u < vertex_count and 0 <= v < vertex_count and u != v):
            raise ValueError(f"invalid edge endpoints {(u, v)!r}")
        if threshold <= 0:
            raise ValueError("edge thresholds must be positive integers")


def optimize_allocations(
    vertex_count: int,
    edges: list[tuple[int, int, int]],
    has_unit_baseline: tuple[bool, ...],
) -> list[list[float]]:
    """Numerically maximize the asymmetric edge-allocation AM-GM bound."""
    _validate_problem(vertex_count, edges, has_unit_baseline)
    allocations = [[0.1, 0.1] for _ in edges]
    incident: list[list[tuple[int, int]]] = [[] for _ in range(vertex_count)]
    for index, (u, v, _) in enumerate(edges):
        incident[u].append((index, 0))
        incident[v].append((index, 1))
    for _ in range(5000):
        maximum_change = 0.0
        for vertex in range(vertex_count):
            values = []
            total = 0.0
            for index, side in incident[vertex]:
                value = edges[index][2] * allocations[index][1 - side]
                values.append((index, side, value))
                total += value
            if not values or total == 0:
                continue
            denominator = max(1.0, total) if has_unit_baseline[vertex] else total
            for index, side, value in values:
                new_value = value / denominator
                maximum_change = max(maximum_change, abs(new_value - allocations[index][side]))
                allocations[index][side] = new_value
        if maximum_change < 1e-14:
            break
    return allocations


def exact_allocation_lower_bound(
    vertex_count: int,
    edges: list[tuple[int, int, int]],
    has_unit_baseline: tuple[bool, ...],
    allocations: list[list[float]],
    *,
    denominator: int,
    radical_scale: int,
) -> Fraction:
    """Round allocations down and return a fully rational lower bound."""
    _validate_problem(vertex_count, edges, has_unit_baseline)
    if denominator <= 0 or radical_scale <= 0:
        raise ValueError("rounding scales must be positive")
    if len(allocations) != len(edges) or any(len(pair) != 2 for pair in allocations):
        raise ValueError("one two-sided allocation is required per edge")
    if any(not math.isfinite(side) or side < 0 for pair in allocations for side in pair):
        raise ValueError("allocations must be finite and nonnegative")

    numerators = [[max(0, math.floor(side * denominator)) for side in pair] for pair in allocations]
    incident: list[list[tuple[int, int]]] = [[] for _ in range(vertex_count)]
    for index, (u, v, _) in enumerate(edges):
        incident[u].append((index, 0))
        incident[v].append((index, 1))
    for entries in incident:
        excess = sum(numerators[index][side] for index, side in entries) - denominator
        while excess > 0:
            index, side = max(entries, key=lambda item: numerators[item[0]][item[1]])
            decrement = min(excess, numerators[index][side])
            numerators[index][side] -= decrement
            excess -= decrement
        assert sum(numerators[index][side] for index, side in entries) <= denominator

    bound = Fraction(sum(has_unit_baseline), 1)
    for index, (u, v, threshold) in enumerate(edges):
        left, right = numerators[index]
        radicand = threshold * left * right
        radical_floor = math.isqrt(radicand * radical_scale * radical_scale)
        bound += Fraction(2 * radical_floor, denominator * radical_scale)
        if has_unit_baseline[u]:
            bound -= Fraction(left, denominator)
        if has_unit_baseline[v]:
            bound -= Fraction(right, denominator)
    return bound


def allocation_certificate(
    vertex_count: int,
    edges: list[tuple[int, int, int]],
    has_unit_baseline: tuple[bool, ...],
    *,
    denominator: int,
    radical_scale: int,
) -> Fraction:
    """Optimize numerically, then certify the rounded allocation exactly."""
    allocations = optimize_allocations(vertex_count, edges, has_unit_baseline)
    return exact_allocation_lower_bound(
        vertex_count,
        edges,
        has_unit_baseline,
        allocations,
        denominator=denominator,
        radical_scale=radical_scale,
    )
