"""Shared finite-graph helpers used by the fixed n=7 certificate chain.

These functions only encode graph relabeling, edge masks, and integer
compositions. They do not assert any of the layer-specific certificate
premises or bounds.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations, permutations
import math
from typing import Iterable, Iterator


@lru_cache(maxsize=None)
def complete_graph_edges(n: int) -> tuple[tuple[int, int], ...]:
    """Return the lexicographically ordered edges of K_n."""
    if n < 0:
        raise ValueError("vertex count must be nonnegative")
    return tuple(combinations(range(n), 2))


@lru_cache(maxsize=None)
def complete_graph_edge_index(n: int) -> dict[tuple[int, int], int]:
    """Return the edge-to-position map for :func:`complete_graph_edges`."""
    return {edge: index for index, edge in enumerate(complete_graph_edges(n))}


@lru_cache(maxsize=4)
def _complete_graph_permutation_indices(n: int) -> tuple[tuple[int, ...], ...]:
    """Return bounded edge-position maps in vertex-permutation order.

    A map entry gives the source status position for each edge in the
    relabeled complete graph.  Avoid retaining factorially large tables for
    larger vertex counts; callers can still build each map with one shared
    edge index when the table is over this small cache budget.
    """
    edges = complete_graph_edges(n)
    if math.factorial(n) * len(edges) > 150_000:
        return ()
    edge_index = complete_graph_edge_index(n)
    return tuple(
        tuple(edge_index[tuple(sorted((permutation[u], permutation[v])))] for u, v in edges)
        for permutation in permutations(range(n))
    )


def edge_mask(edges: Iterable[tuple[int, int]], n: int) -> int:
    """Encode a simple graph as a bit mask in K_n edge order."""
    index = complete_graph_edge_index(n)
    mask = 0
    for edge in edges:
        if len(edge) != 2:
            raise ValueError(f"expected a two-endpoint edge, got {edge!r}")
        u, v = sorted(edge)
        try:
            bit = index[(u, v)]
        except KeyError as exc:
            raise ValueError(f"edge {edge!r} is not an edge of K_{n}") from exc
        mask |= 1 << bit
    return mask


def permuted_status(
    status: tuple[int, ...], permutation: tuple[int, ...], n: int
) -> tuple[int, ...]:
    """Relabel a complete-graph edge-status vector by a vertex permutation."""
    edges = complete_graph_edges(n)
    if len(status) != len(edges):
        raise ValueError(f"K_{n} status must contain {len(edges)} entries")
    if len(permutation) != n or set(permutation) != set(range(n)):
        raise ValueError(f"expected a permutation of range({n})")
    return permuted_status_on_edges(status, permutation, edges)


def permuted_status_on_edges(
    status: tuple[int, ...],
    permutation: tuple[int, ...],
    edges: tuple[tuple[int, int], ...] | list[tuple[int, int]],
) -> tuple[int, ...]:
    """Relabel statuses when the caller already has the edge order."""
    index = {edge: position for position, edge in enumerate(edges)}
    n = len(permutation)
    if set(permutation) != set(range(n)):
        raise ValueError(f"expected a permutation of range({n})")
    if len(status) != len(edges):
        raise ValueError("status vector must match the supplied edge order")
    return tuple(status[index[tuple(sorted((permutation[u], permutation[v])))]] for u, v in edges)


def canonical_status(status: tuple[int, ...], n: int) -> tuple[int, ...]:
    """Lexicographically least edge-status vector over all vertex labels."""
    edges = complete_graph_edges(n)
    if len(status) != len(edges):
        raise ValueError(f"K_{n} status has the wrong number of entries")
    permutation_indices = _complete_graph_permutation_indices(n)
    if permutation_indices:
        return min(
            tuple(status[position] for position in positions) for positions in permutation_indices
        )

    edge_index = complete_graph_edge_index(n)
    return min(
        tuple(status[edge_index[tuple(sorted((permutation[u], permutation[v])))]] for u, v in edges)
        for permutation in permutations(range(n))
    )


def status_automorphisms(status: tuple[int, ...], n: int) -> tuple[tuple[int, ...], ...]:
    """All vertex permutations preserving an edge-status vector."""
    edges = complete_graph_edges(n)
    if len(status) != len(edges):
        raise ValueError(f"K_{n} status has the wrong number of entries")
    permutation_indices = _complete_graph_permutation_indices(n)
    if permutation_indices:
        return tuple(
            permutation
            for permutation, positions in zip(permutations(range(n)), permutation_indices)
            if tuple(status[position] for position in positions) == status
        )

    edge_index = complete_graph_edge_index(n)
    return tuple(
        permutation
        for permutation in permutations(range(n))
        if tuple(
            status[edge_index[tuple(sorted((permutation[u], permutation[v])))]] for u, v in edges
        )
        == status
    )


def compositions(
    total: int, length: int, prefix: tuple[int, ...] = ()
) -> Iterator[tuple[int, ...]]:
    """Yield ordered nonnegative integer compositions in lexicographic order."""
    if total < 0:
        return
    if length < 1:
        raise ValueError("composition length must be positive")
    if length == 1:
        yield prefix + (total,)
        return
    for first in range(total + 1):
        yield from compositions(total - first, length - 1, prefix + (first,))
