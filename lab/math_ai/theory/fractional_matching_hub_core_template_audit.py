"""Audit the fractional-Berge hub/core template theorem.

For a graph G on r vertices let delta(G)=max_A(i(G-A)-|A|).  The fractional
Berge formula says nu_f(G)=(r-delta(G))/2.  This program independently checks,
for every graph on at most six vertices, that delta(G)>=d is equivalent to G
being a subgraph of one of the generated hub/core templates T(A,R).

It also regenerates the r=7 template families used in the K=32,35,38
certificates and their exact union counts by edge number.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import itertools
import json
from collections import Counter

HERE = _ws.data_dir("results")
OUTPUT = HERE / "fractional_matching_hub_core_template_audit.json"


def edge_data(r: int) -> tuple[list[tuple[int, int]], dict[tuple[int, int], int]]:
    edges = list(itertools.combinations(range(r), 2))
    return edges, {edge: index for index, edge in enumerate(edges)}


def deficiency(mask: int, r: int, edges: list[tuple[int, int]]) -> int:
    adjacency = [0] * r
    for index, (u, v) in enumerate(edges):
        if mask >> index & 1:
            adjacency[u] |= 1 << v
            adjacency[v] |= 1 << u
    best = -r
    universe = (1 << r) - 1
    for deleted in range(1 << r):
        remaining = universe ^ deleted
        isolated = sum(
            1
            for vertex in range(r)
            if remaining >> vertex & 1 and not (adjacency[vertex] & remaining)
        )
        best = max(best, isolated - deleted.bit_count())
    return best


def hub_core_templates(r: int, d: int) -> set[int]:
    """Return the distinct witness templates for delta(G)>=d.

    A has a vertices and is the hub set.  R is a core of the maximum allowed
    size r-2a-d outside A.  A template contains every edge incident with A and
    every edge internal to R.
    """

    edges, _ = edge_data(r)
    templates: set[int] = set()
    if not 0 <= d <= r:
        return templates
    for a in range((r - d) // 2 + 1):
        core_size = r - 2 * a - d
        for hubs_tuple in itertools.combinations(range(r), a):
            hubs = set(hubs_tuple)
            outside = [vertex for vertex in range(r) if vertex not in hubs]
            for core_tuple in itertools.combinations(outside, core_size):
                core = set(core_tuple)
                template = sum(
                    1 << index
                    for index, (u, v) in enumerate(edges)
                    if u in hubs or v in hubs or (u in core and v in core)
                )
                templates.add(template)
    return templates


def inclusion_maximal(templates: set[int]) -> set[int]:
    return {
        template
        for template in templates
        if not any(template != other and template & ~other == 0 for other in templates)
    }


def contained_in_family(mask: int, templates: set[int]) -> bool:
    return any(mask & ~template == 0 for template in templates)


def audit_all_graphs_through_six() -> dict[str, object]:
    result: dict[str, object] = {}
    for r in range(1, 7):
        edges, _ = edge_data(r)
        templates_by_d = {d: hub_core_templates(r, d) for d in range(r + 1)}
        counts_by_deficiency = Counter()
        for mask in range(1 << len(edges)):
            delta = deficiency(mask, r, edges)
            counts_by_deficiency[delta] += 1
            for d, templates in templates_by_d.items():
                direct = delta >= d
                generated = contained_in_family(mask, templates)
                if direct != generated:
                    raise AssertionError((r, mask, delta, d))
        result[str(r)] = {
            "graphs": 1 << len(edges),
            "deficiency_distribution": dict(sorted(counts_by_deficiency.items())),
            "template_counts": {
                str(d): {
                    "distinct_witness": len(templates),
                    "inclusion_maximal": len(inclusion_maximal(templates)),
                }
                for d, templates in templates_by_d.items()
            },
        }
    return result


def union_by_edge_count(templates: set[int]) -> Counter[int]:
    union: set[int] = set()
    # Inclusion-maximal templates have the same union and avoid redundant work.
    for template in inclusion_maximal(templates):
        submask = template
        while True:
            union.add(submask)
            if submask == 0:
                break
            submask = (submask - 1) & template
    return Counter(mask.bit_count() for mask in union)


def audit_seven_vertex_frontier() -> dict[str, object]:
    expected = {
        # d=r-2s for the cutoffs nu_f<=2,5/2,3 used at K=32,35,38.
        3: {
            "witness": 161,
            "maximal": 56,
            "selected": {6: 9072, 7: 6825, 8: 3465, 9: 1155, 10: 231, 11: 21},
        },
        2: {
            "witness": 182,
            "maximal": 182,
            "selected": {6: 13307, 7: 10815, 8: 5250, 9: 1505, 10: 252, 11: 21},
        },
        1: {
            "witness": 357,
            "maximal": 147,
            "selected": {
                6: 52332,
                7: 101220,
                8: 143010,
                9: 145425,
                10: 105336,
                11: 53676,
                12: 18865,
                13: 4410,
                14: 630,
                15: 42,
            },
        },
    }
    result: dict[str, object] = {}
    for d, check in expected.items():
        templates = hub_core_templates(7, d)
        maximal = inclusion_maximal(templates)
        counts = union_by_edge_count(templates)
        assert len(templates) == check["witness"]
        assert len(maximal) == check["maximal"]
        assert {edge_count: counts[edge_count] for edge_count in check["selected"]} == check[
            "selected"
        ]
        result[str(d)] = {
            "fractional_matching_cutoff": (7 - d) / 2,
            "distinct_witness_templates": len(templates),
            "inclusion_maximal_templates": len(maximal),
            "union_graphs": sum(counts.values()),
            "union_by_edge_count": dict(sorted(counts.items())),
        }

    # The six-vertex d=2 family is the 90-template/5156-mask E3 family used
    # by the K=38 high-layer prefilter.
    six_templates = hub_core_templates(6, 2)
    six_counts = union_by_edge_count(six_templates)
    assert len(six_templates) == 90
    assert sum(six_counts.values()) == 5157  # includes the empty graph
    result["six_vertex_d2_crosscheck"] = {
        "distinct_witness_templates": len(six_templates),
        "inclusion_maximal_templates": len(inclusion_maximal(six_templates)),
        "nonempty_union_graphs": sum(six_counts.values()) - 1,
    }
    return result


def main() -> None:
    result = {
        "claim": "fractional-Berge hub/core template theorem",
        "status": "PASS",
        "exhaustive_all_graphs_r_at_most_6": audit_all_graphs_through_six(),
        "seven_vertex_frontier_crosschecks": audit_seven_vertex_frontier(),
    }
    write_json(OUTPUT, result, ensure_ascii=False, indent=2, sort_keys=True)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    print("PASS")


if __name__ == "__main__":
    main()
