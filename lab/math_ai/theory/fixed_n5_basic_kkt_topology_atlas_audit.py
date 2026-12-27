from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import itertools
import json
from pathlib import Path

N = 5
EDGES = list(itertools.combinations(range(N), 2))


def adjacency(edges: list[tuple[int, int]]) -> list[set[int]]:
    out = [set() for _ in range(N)]
    for a, b in edges:
        out[a].add(b)
        out[b].add(a)
    return out


def components(adj: list[set[int]]) -> list[list[int]]:
    seen: set[int] = set()
    result: list[list[int]] = []
    for root in range(N):
        if root in seen:
            continue
        stack = [root]
        seen.add(root)
        block: list[int] = []
        while stack:
            u = stack.pop()
            block.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        result.append(block)
    return result


def is_bipartite(adj: list[set[int]], vertices: list[int]) -> bool:
    color: dict[int, int] = {}
    for root in vertices:
        if root in color:
            continue
        color[root] = 0
        stack = [root]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in color:
                    color[v] = 1 - color[u]
                    stack.append(v)
                elif color[v] == color[u]:
                    return False
    return True


def canonical_mask(edges: list[tuple[int, int]]) -> int:
    edge_set = {tuple(sorted(e)) for e in edges}
    best = 1 << len(EDGES)
    for p in itertools.permutations(range(N)):
        mask = 0
        for bit, (a, b) in enumerate(EDGES):
            if tuple(sorted((p[a], p[b]))) in edge_set:
                mask |= 1 << bit
        best = min(best, mask)
    return best


def classify(edges: list[tuple[int, int]]) -> tuple[bool, dict[str, object]]:
    adj = adjacency(edges)
    if any(not adj[i] for i in range(N)):
        return False, {}
    blocks = components(adj)
    types = []
    for block in blocks:
        internal_edges = sum(1 for a, b in edges if a in block and b in block)
        bip = is_bipartite(adj, block)
        expected = len(block) - (1 if bip else 0)
        if internal_edges != expected:
            return False, {}
        types.append({"vertices": len(block), "edges": internal_edges, "bipartite": bip})
    return True, {
        "edges": len(edges),
        "component_sizes": sorted(len(b) for b in blocks),
        "degree_sequence": sorted(len(adj[i]) for i in range(N)),
        "component_types": types,
    }


def main() -> None:
    classes: dict[int, dict[str, object]] = {}
    labeled = 0
    for mask in range(1 << len(EDGES)):
        edges = [EDGES[i] for i in range(len(EDGES)) if (mask >> i) & 1]
        ok, meta = classify(edges)
        if not ok:
            continue
        labeled += 1
        key = canonical_mask(edges)
        classes.setdefault(key, {**meta, "representative_edges": edges, "labeled_count": 0})
        classes[key]["labeled_count"] = int(classes[key]["labeled_count"]) + 1

    rows = sorted(
        classes.values(),
        key=lambda r: (int(r["edges"]), r["component_sizes"], r["degree_sequence"]),
    )
    failures = []
    if len(rows) != 9:
        failures.append({"reason": "class count", "actual": len(rows), "expected": 9})
    if sum(int(r["labeled_count"]) for r in rows) != labeled:
        failures.append({"reason": "labeled orbit accounting"})
    if sorted(r["component_sizes"] for r in rows).count([2, 3]) != 2:
        failures.append({"reason": "expected exactly two 3+2 classes"})

    result = {
        "labeled_basic_supports": labeled,
        "unlabeled_classes": len(rows),
        "classes": rows,
        "failures": failures,
    }
    write_json_report(
        _ws.data_dir("results") / "fixed_n5_basic_kkt_topology_atlas_audit.json", result
    )
    print(
        json.dumps(
            {
                "labeled_basic_supports": labeled,
                "unlabeled_classes": len(rows),
                "failures": failures,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
