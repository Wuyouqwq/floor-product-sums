"""Audit completed multistart integer-graph searches against the r=4 closed form.

The eight JSONL shards were launched before the residue-four family was
recognized.  This script checks whether any returned graph beats the later
closed form and classifies whether its demand graph is isomorphic to the
canonical symmetric family.

The search itself is heuristic and uses floating-point graph solves; this
audit is therefore a regression/negative-search summary, not a proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
from decimal import Decimal
import itertools
import json
from pathlib import Path

from math_ai.theory.fixed_n4_r4_family_identity_audit import r4_closed_cost

ROOT = _ws.project_root()
RESULTS = _ws.data_dir("results")
OUTPUT = RESULTS / "fixed_n4_multistart_vs_closed_audit.json"
PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def canonical_graph(weights: tuple[int, ...]) -> tuple[int, ...]:
    if len(weights) != 6:
        raise ValueError(weights)
    edge = {frozenset(pair): weight for pair, weight in zip(PAIRS, weights)}
    representations = []
    for permutation in itertools.permutations(range(4)):
        representations.append(
            tuple(edge[frozenset((permutation[i], permutation[j]))] for i, j in PAIRS)
        )
    return min(representations)


def family_weights(q: int, k: int) -> tuple[int, ...]:
    a, b, e, c = q + k + 1, q + 1, q, q - k + 1
    return a, b, e, b, e, c


def main() -> None:
    rows = []
    shard_counts = {}
    for shard in range(8):
        path = RESULTS / f"fixed_n4_graph_multistart_r{shard}.jsonl"
        items = [
            json.loads(line) for line in _ws.read_text(path, encoding="utf-8").splitlines() if line
        ]
        shard_counts[str(shard)] = len(items)
        rows.extend(items)

    below = []
    deltas = []
    isomorphic = 0
    nonisomorphic_near_equal = []
    active_supports = Counter()
    total_evaluations = 0
    total_rejections = 0
    for row in rows:
        m = int(row["M"])
        if m % 6 != 4:
            raise AssertionError(f"unexpected residue at M={m}")
        q = (m - 4) // 6
        closed, k, branch = r4_closed_cost(q, precision=100)
        final = Decimal(str(row["final_cost"]))
        delta = final - closed
        deltas.append((delta, m, branch))
        if delta < Decimal("-2e-10"):
            below.append({"M": m, "delta": str(delta), "weights": row["final_weights"]})
        final_canonical = canonical_graph(tuple(map(int, row["final_weights"])))
        family_canonical = canonical_graph(family_weights(q, k))
        same = final_canonical == family_canonical
        isomorphic += int(same)
        if not same and abs(delta) <= Decimal("2e-10"):
            nonisomorphic_near_equal.append(
                {
                    "M": m,
                    "q": q,
                    "k": k,
                    "branch": branch,
                    "delta": str(delta),
                    "final_weights": row["final_weights"],
                    "canonical_family": list(family_canonical),
                }
            )
        active = tuple(row.get("active_result", {}).get("active_edge_indices", []))
        active_supports[str(active)] += 1
        total_evaluations += int(row.get("graph_evaluations", 0))
        total_rejections += int(row.get("rejected_solver_failures", 0))

    deltas.sort()
    result = {
        "shard_counts": shard_counts,
        "rows": len(rows),
        "unique_M": len({int(row["M"]) for row in rows}),
        "M_range": [min(int(row["M"]) for row in rows), max(int(row["M"]) for row in rows)],
        "total_graph_evaluations": total_evaluations,
        "total_rejected_solver_failures": total_rejections,
        "minimum_final_minus_closed": str(deltas[0][0]),
        "maximum_final_minus_closed": str(deltas[-1][0]),
        "graphs_below_closed_beyond_2e_10": below,
        "canonical_family_isomorphic_count": isomorphic,
        "nonisomorphic_near_equal_count": len(nonisomorphic_near_equal),
        "nonisomorphic_near_equal_examples": nonisomorphic_near_equal[:100],
        "active_support_counts": dict(active_supports),
        "status": "heuristic multistart regression against exact candidate closed form; not exhaustive",
    }
    _ws.output_path(OUTPUT).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
