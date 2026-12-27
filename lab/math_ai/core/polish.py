"""Fast numerical polishing for a fixed positive integer weighted graph.

The primal problem is

    min sum_i x_i  subject to x_i*x_j >= a_ij, x_i > 0.

In log coordinates it is convex.  This module maximizes its Lagrange dual by
exact one-edge coordinate updates.  It is intended for candidate discovery and
high-quality numerical cross-checks; a publication proof should additionally
record directed-rounding or exact certificates.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable, Sequence


@dataclass(frozen=True, slots=True)
class Edge:
    i: int
    j: int
    weight: int

    def __post_init__(self) -> None:
        if self.i < 0 or self.j < 0 or self.i >= self.j:
            raise ValueError("edge endpoints must satisfy 0 <= i < j")
        if self.weight <= 0:
            raise ValueError("only positive weighted edges belong in the graph")


@dataclass(frozen=True, slots=True)
class PolishResult:
    x: tuple[float, ...]
    lambdas: tuple[float, ...]
    dual_value: float
    feasible_cost: float
    raw_cost: float
    scale_to_feasible: float
    max_kkt_residual: float
    sweeps: int
    converged: bool


def graph_from_partition(parts: Sequence[int], denominator: int) -> tuple[int, tuple[Edge, ...]]:
    """Build the exact floor graph of x_i=parts[i]/sqrt(denominator)."""
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    if not parts or any(q <= 0 for q in parts):
        raise ValueError("parts must be a non-empty sequence of positive integers")
    edges: list[Edge] = []
    for i, qi in enumerate(parts):
        for j in range(i + 1, len(parts)):
            weight = (qi * parts[j]) // denominator
            if weight:
                edges.append(Edge(i, j, weight))
    return len(parts), tuple(edges)


def score_partition(parts: Sequence[int], denominator: int) -> int:
    return sum(
        (parts[i] * parts[j]) // denominator
        for i in range(len(parts))
        for j in range(i + 1, len(parts))
    )


def score_float(
    x: Sequence[float], *, integer_guard: float = 2e-10
) -> tuple[int, tuple[tuple[int, int, float], ...]]:
    """Score a floating vector and report products too close to an integer.

    Ambiguous products are rounded to the nearest integer for discovery.  The
    returned ambiguity list must be empty before treating the score as a clean
    numerical verification.
    """
    score = 0
    ambiguous: list[tuple[int, int, float]] = []
    for i, xi in enumerate(x):
        for j in range(i + 1, len(x)):
            product = xi * x[j]
            nearest = round(product)
            if nearest > 0 and abs(product - nearest) <= integer_guard * max(1.0, abs(product)):
                ambiguous.append((i, j, product))
                score += int(nearest)
            else:
                score += math.floor(product)
    return score, tuple(ambiguous)


def _validate_graph(n: int, edges: Sequence[Edge]) -> None:
    if n <= 0:
        raise ValueError("n must be positive")
    degree = [0] * n
    seen: set[tuple[int, int]] = set()
    for edge in edges:
        if edge.j >= n:
            raise ValueError("edge endpoint outside graph")
        key = (edge.i, edge.j)
        if key in seen:
            raise ValueError(f"duplicate edge {key}")
        seen.add(key)
        degree[edge.i] += 1
        degree[edge.j] += 1
    if any(d == 0 for d in degree):
        raise ValueError("remove isolated vertices before polishing")


def polish_graph(
    n: int,
    edges: Iterable[Edge],
    *,
    tolerance: float = 2e-13,
    max_sweeps: int = 200_000,
) -> PolishResult:
    """Solve a fixed graph numerically by dual edge-coordinate ascent.

    For one edge e=(i,j), holding all other multipliers fixed, the maximizing
    multiplier mu is the nonnegative root of

        (base_i + mu) * (base_j + mu) = a_e.

    Every update is therefore closed-form and monotonically improves the dual.
    """
    edge_list = tuple(edges)
    _validate_graph(n, edge_list)

    degrees = [0] * n
    for edge in edge_list:
        degrees[edge.i] += 1
        degrees[edge.j] += 1

    lambdas = [math.sqrt(edge.weight) / max(degrees[edge.i], degrees[edge.j]) for edge in edge_list]
    s = [0.0] * n
    for value, edge in zip(lambdas, edge_list):
        s[edge.i] += value
        s[edge.j] += value

    converged = False
    max_change = math.inf
    sweep = 0
    for sweep in range(1, max_sweeps + 1):
        max_change = 0.0
        for k, edge in enumerate(edge_list):
            old = lambdas[k]
            base_i = max(0.0, s[edge.i] - old)
            base_j = max(0.0, s[edge.j] - old)
            discriminant = (base_i - base_j) ** 2 + 4.0 * edge.weight
            new = 0.5 * (math.sqrt(discriminant) - base_i - base_j)
            if new < 0.0:
                new = 0.0
            delta = new - old
            if delta:
                lambdas[k] = new
                s[edge.i] += delta
                s[edge.j] += delta
                max_change = max(max_change, abs(delta) / max(1.0, new, old))

        if max_change <= tolerance:
            converged = True
            break

    worst_ratio = 1.0
    max_residual = 0.0
    for value, edge in zip(lambdas, edge_list):
        product = s[edge.i] * s[edge.j]
        ratio = edge.weight / product
        worst_ratio = max(worst_ratio, ratio)
        if value > tolerance:
            residual = abs(product / edge.weight - 1.0)
        else:
            residual = max(0.0, ratio - 1.0)
        max_residual = max(max_residual, residual)

    scale = math.sqrt(worst_ratio)
    feasible = tuple(scale * value for value in s)
    raw_cost = sum(s)
    feasible_cost = sum(feasible)

    dual_value = 0.0
    for value, edge in zip(lambdas, edge_list):
        if value:
            dual_value += value * math.log(edge.weight)
    for value in s:
        if value <= 0.0:
            raise ArithmeticError("dual iterate produced a nonpositive vertex sum")
        dual_value += value - value * math.log(value)

    return PolishResult(
        x=feasible,
        lambdas=tuple(lambdas),
        dual_value=dual_value,
        feasible_cost=feasible_cost,
        raw_cost=raw_cost,
        scale_to_feasible=scale,
        max_kkt_residual=max_residual,
        sweeps=sweep,
        converged=converged,
    )
