from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import itertools
import json
import random

P = 1_000_000_007


def rank_mod(matrix: list[list[int]]) -> int:
    if not matrix:
        return 0
    a = [row[:] for row in matrix]
    rows, cols = len(a), len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if a[r][col] % P), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col] % P, P - 2, P)
        a[rank] = [(v * inv) % P for v in a[rank]]
        for r in range(rows):
            if r != rank and a[r][col] % P:
                c = a[r][col] % P
                a[r] = [(a[r][j] - c * a[rank][j]) % P for j in range(cols)]
        rank += 1
        if rank == rows:
            break
    return rank


def topology_independent(n: int, edges: list[tuple[int, int]]) -> bool:
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    seen: set[int] = set()
    for root in range(n):
        if root in seen or not adj[root]:
            continue
        stack = [root]
        seen.add(root)
        vertices: list[int] = []
        while stack:
            u = stack.pop()
            vertices.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        edge_count = sum(1 for u, v in edges if u in vertices and v in vertices)
        color: dict[int, int] = {}
        bip = True
        for s in vertices:
            if s in color:
                continue
            color[s] = 0
            todo = [s]
            while todo:
                u = todo.pop()
                for v in adj[u]:
                    if v not in color:
                        color[v] = 1 - color[u]
                        todo.append(v)
                    elif color[v] == color[u]:
                        bip = False
        if bip:
            if edge_count > len(vertices) - 1:
                return False
        elif edge_count > len(vertices):
            return False
        # A connected non-bipartite graph with <=v edges is necessarily an odd
        # unicycle when it has v edges, or a tree cannot be non-bipartite.
    return True


def incidence_rank(n: int, edges: list[tuple[int, int]]) -> int:
    if not edges:
        return 0
    matrix = [[0] * len(edges) for _ in range(n)]
    for j, (u, v) in enumerate(edges):
        matrix[u][j] = 1
        matrix[v][j] = 1
    return rank_mod(matrix)


def check_graph(n: int, edges: list[tuple[int, int]]) -> bool:
    return (incidence_rank(n, edges) == len(edges)) == topology_independent(n, edges)


def main() -> None:
    failures: list[dict[str, object]] = []
    exhaustive = 0
    per_n = {}
    for n in range(2, 7):
        all_edges = list(itertools.combinations(range(n), 2))
        count = 0
        for mask in range(1 << len(all_edges)):
            edges = [e for i, e in enumerate(all_edges) if (mask >> i) & 1]
            count += 1
            if not check_graph(n, edges):
                failures.append({"n": n, "mask": mask, "edges": edges})
        exhaustive += count
        per_n[str(n)] = count

    rng = random.Random(20260819)
    n = 7
    all_edges = list(itertools.combinations(range(n), 2))
    random_checks = 100_000
    for _ in range(random_checks):
        mask = rng.getrandbits(len(all_edges))
        edges = [e for i, e in enumerate(all_edges) if (mask >> i) & 1]
        if not check_graph(n, edges):
            failures.append({"n": n, "mask": mask, "edges": edges})

    result = {
        "exhaustive_graphs_n2_to_n6": exhaustive,
        "per_n": per_n,
        "random_graphs_n7": random_checks,
        "prime": P,
        "failures": failures,
    }
    write_json(
        _ws.data_dir("results") / "fixed_graph_kkt_pseudoforest_audit.json",
        result,
        ensure_ascii=False,
        indent=2,
    )
    print(json.dumps({k: v for k, v in result.items() if k != "failures"}, indent=2))
    print(f"failures={len(failures)}")


if __name__ == "__main__":
    main()
