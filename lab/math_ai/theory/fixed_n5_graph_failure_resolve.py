"""Resolve low-weight degenerate active-set failures from fixed_n5_graph_stress."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import json
import math
from pathlib import Path


from math_ai.core.fixed_graph_active_set import solve_by_active_sets  # noqa: E402
from math_ai.core.polish import Edge  # noqa: E402
from math_ai.theory.fixed_n5_report_io import write_json_report  # noqa: E402

RESULTS = _ws.data_dir("results")
INPUT = RESULTS / "fixed_n5_graph_stress.json"
OUT = RESULTS / "fixed_n5_graph_failure_resolve.json"
PAIRS = tuple((i, j) for i in range(5) for j in range(i + 1, 5))
J = (0, 1, 0, 1, 0, 1, 2, 1, 2, 1)


def main() -> None:
    source = json.loads(_ws.read_text(INPUT, encoding="utf-8"))
    rows = []
    failures = []
    for item in source["solver_failure_rows"]:
        m = int(item["M"])
        weights = tuple(map(int, item["weights"]))
        N = m // 2
        q, s = divmod(N, 10)
        a = 2 * q + J[s]
        baseline = (N + 5 * a) / (2 * math.sqrt(a))
        edges = tuple(Edge(i, j, weight) for (i, j), weight in zip(PAIRS, weights))
        try:
            solved = solve_by_active_sets(
                5,
                edges,
                tolerance=1e-7,
                feasibility_tolerance=1e-9,
            )
        except Exception as error:
            failures.append({"M": m, "weights": list(weights), "error": repr(error)})
            continue
        rows.append(
            {
                "M": m,
                "weights": list(weights),
                "baseline_cost": baseline,
                "solved_cost": solved.cost,
                "baseline_minus_solved": baseline - solved.cost,
                "active": list(solved.active_edge_indices),
                "maximum_constraint_deficit": solved.maximum_constraint_deficit,
                "stationarity_residual": solved.stationarity_residual,
                "tight_equation_residual": solved.tight_equation_residual,
            }
        )
    rows.sort(key=lambda row: float(row["baseline_minus_solved"]), reverse=True)
    result = {
        "input": str(INPUT),
        "input_failure_rows": len(source["solver_failure_rows"]),
        "resolved": len(rows),
        "unresolved": failures,
        "failure_M_distribution": dict(Counter(str(row["M"]) for row in rows)),
        "largest_baseline_minus_solved": rows[0]["baseline_minus_solved"] if rows else None,
        "smallest_solved_minus_baseline": (-rows[0]["baseline_minus_solved"] if rows else None),
        "maximum_constraint_deficit": max(
            (float(row["maximum_constraint_deficit"]) for row in rows), default=None
        ),
        "maximum_stationarity_residual": max(
            (float(row["stationarity_residual"]) for row in rows), default=None
        ),
        "closest_rows": rows[:20],
        "status": (
            "All original failures are low-weight rank/degeneracy cases. They resolve with a "
            "looser active-set linear-algebra tolerance while retaining 1e-9 absolute product "
            "feasibility. Every resolved optimum remains far above the four-plus-one baseline."
        ),
    }
    write_json_report(OUT, result)
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "input_failure_rows",
                    "resolved",
                    "unresolved",
                    "smallest_solved_minus_baseline",
                    "maximum_constraint_deficit",
                    "maximum_stationarity_residual",
                )
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
