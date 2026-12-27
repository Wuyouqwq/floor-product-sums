"""Exact radical coordinates for four-edge triangle-plus-pendant KKT supports."""

from __future__ import annotations

from decimal import Decimal, localcontext


def coordinates(
    weights: tuple[int, int, int, int, int, int],
    active: tuple[int, int, int, int],
    *,
    precision: int = 100,
) -> tuple[Decimal, Decimal, Decimal, Decimal]:
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    if len(active) != 4:
        raise ValueError(f"expected four active edges, got {active}")
    adjacency = [set() for _ in range(4)]
    for edge_index in active:
        i, j = pairs[edge_index]
        adjacency[i].add(j)
        adjacency[j].add(i)
    pendants = [vertex for vertex in range(4) if len(adjacency[vertex]) == 1]
    if len(pendants) != 1:
        raise ValueError(f"active support is not triangle-plus-pendant: {active}")
    pendant = pendants[0]
    attachment = next(iter(adjacency[pendant]))
    triangle_other = [vertex for vertex in range(4) if vertex not in (pendant, attachment)]
    v, w = triangle_other
    required = {
        frozenset((attachment, v)),
        frozenset((attachment, w)),
        frozenset((v, w)),
        frozenset((pendant, attachment)),
    }
    present = {frozenset(pairs[index]) for index in active}
    if present != required:
        raise ValueError(f"active support is not triangle-plus-pendant: {active}")

    edge_weight = {frozenset(pair): Decimal(weight) for pair, weight in zip(pairs, weights)}
    uv = edge_weight[frozenset((attachment, v))]
    uw = edge_weight[frozenset((attachment, w))]
    vw = edge_weight[frozenset((v, w))]
    pu = edge_weight[frozenset((pendant, attachment))]
    with localcontext() as context:
        context.prec = precision + 16
        result = [Decimal(0)] * 4
        result[attachment] = (uv * uw / vw).sqrt()
        result[v] = uv / result[attachment]
        result[w] = uw / result[attachment]
        result[pendant] = pu / result[attachment]
        context.prec = precision
        return tuple(+value for value in result)  # type: ignore[return-value]


def cost(
    weights: tuple[int, int, int, int, int, int],
    active: tuple[int, int, int, int],
    *,
    precision: int = 100,
) -> Decimal:
    return sum(coordinates(weights, active, precision=precision), Decimal(0))


def maximum_deficit(
    weights: tuple[int, int, int, int, int, int],
    x: tuple[Decimal, Decimal, Decimal, Decimal],
) -> Decimal:
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    return max(Decimal(weight) - x[i] * x[j] for weight, (i, j) in zip(weights, pairs))
