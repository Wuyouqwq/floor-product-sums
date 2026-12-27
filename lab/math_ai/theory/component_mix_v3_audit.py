"""Compare the long two-component radical scan with the final-v3 envelope."""

from __future__ import annotations

from math_ai import workspace as _ws

from ._io import iter_jsonl, write_json

import csv
from decimal import Decimal, getcontext
import json

MIX_PATH = _ws.data_dir("results") / "component_mix_t200_frontier.jsonl"
FRONTIER_PATH = (
    _ws.data_dir("frontier") / "merged_m100000" / "final_v3" / "final_candidates_by_m.csv"
)
OUT_PATH = _ws.data_dir("results") / "component_mix_t200_vs_v3.json"


def main() -> None:
    getcontext().prec = 100
    with _ws.open_input(FRONTIER_PATH, encoding="utf-8", newline="") as handle:
        costs = {int(row["m"]): Decimal(row["cost_decimal"]) for row in csv.DictReader(handle)}

    compared = []
    scan_rows = 0
    for row in iter_jsonl(MIX_PATH):
        scan_rows += 1
        score = int(row["score"])
        if score not in costs:
            continue
        delta = Decimal(row["cost"]) - costs[score]
        compared.append(
            {
                "score": score,
                "cost_delta": str(delta),
                "cost_expression": row["cost_expression"],
                "witness": row["witnesses"][0],
            }
        )

    improvements = sorted(
        (row for row in compared if Decimal(row["cost_delta"]) < 0),
        key=lambda row: Decimal(row["cost_delta"]),
    )
    ties = sorted(
        (row for row in compared if Decimal(row["cost_delta"]) == 0), key=lambda row: row["score"]
    )
    misses = sorted(
        (row for row in compared if Decimal(row["cost_delta"]) > 0),
        key=lambda row: Decimal(row["cost_delta"]),
    )
    result = {
        "component_scan_rows": scan_rows,
        "rows_in_final_v3_range": len(compared),
        "strict_improvements": len(improvements),
        "exact_ties": len(ties),
        "strictly_dominated": len(misses),
        "nearest_dominated": misses[:25],
        "coverage": {
            "squarefree_radicals_at_most": 15,
            "cost_at_most": 200,
            "tail_multiplicity_at_most_per_component": 4,
            "components_in_original_run": 19465,
            "component_pairs_evaluated_in_original_run": 76640396,
        },
        "interpretation": "Strong negative evidence for this exact two-KKT-component class; not a global completeness claim.",
    }
    write_json(OUT_PATH, result, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
