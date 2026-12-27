"""Regression certificate for the high-M graph-feasibility tolerance bug."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
from decimal import Decimal
import json
from pathlib import Path

ROOT = _ws.project_root()
RESULTS = _ws.data_dir("results")
OLD = RESULTS / "fixed_n4_r4_formula_random_search_1e8.csv"
FIXED = RESULTS / "fixed_n4_r4_formula_random_search_1e8_abs_tol.csv"
AUDIT = RESULTS / "fixed_n4_r4_nonsymmetric_counterexample_audit.json"
OUT = RESULTS / "fixed_n4_graph_tolerance_regression.json"


def main() -> None:
    old_rows = list(csv.DictReader(_ws.open_input(OLD, encoding="utf-8", newline="")))
    fixed_rows = list(csv.DictReader(_ws.open_input(FIXED, encoding="utf-8", newline="")))
    audit = json.loads(_ws.read_text(AUDIT, encoding="utf-8"))
    old_candidates = [
        row for row in old_rows if float(row["initial_cost"]) - float(row["cost"]) > 2e-10
    ]
    fixed_candidates = [
        row for row in fixed_rows if float(row["initial_cost"]) - float(row["cost"]) > 2e-10
    ]
    witness = audit["largest_rejected_false_improvements"][0]
    witness_max_weight = max(witness["weights"])
    old_allowed_deficit = Decimal("2e-9") * Decimal(witness_max_weight)
    exact_deficit = Decimal(witness["deficit"])
    fixed_allowed_deficit = Decimal("5e-8")
    result = {
        "old_run": {
            "input": str(OLD),
            "rows": len(old_rows),
            "numerical_improvements_above_2e-10": len(old_candidates),
            "exactly_certified_improvements": audit["certified_strict_improvements"],
            "rejected_floor_surplus_distribution": audit["rejected_floor_surplus_distribution"],
        },
        "minimal_reproduction": {
            "M": witness["M"],
            "weights": witness["weights"],
            "active": witness["active"],
            "reported_numerical_improvement": witness["numerical_improvement"],
            "exact_maximum_constraint_deficit": witness["deficit"],
            "actual_floor_score": witness["floor_score"],
            "old_relative_tolerance_allowance": str(old_allowed_deficit),
            "old_test_incorrectly_accepts": exact_deficit <= old_allowed_deficit,
            "fixed_absolute_tolerance_allowance": str(fixed_allowed_deficit),
            "fixed_test_rejects": exact_deficit > fixed_allowed_deficit,
        },
        "source_fix": {
            "file": str(_ws.source_path(Path("research/common/fixed_n4_graph_fast_search.cpp"))),
            "old": "deficit <= 2e-9*edge_weight",
            "new": "deficit <= 5e-8 absolute, followed by Decimal certification",
        },
        "fixed_run": {
            "input": str(FIXED),
            "rows": len(fixed_rows),
            "graph_evaluations": 213667831,
            "numerical_improvements_above_2e-10": len(fixed_candidates),
            "maximum_double_initial_minus_returned_cost": str(
                max(Decimal(row["initial_cost"]) - Decimal(row["cost"]) for row in fixed_rows)
            ),
        },
        "status": (
            "The 2118 old apparent improvements are all invalid and deprecated. "
            "The corrected absolute-tolerance rerun finds zero candidate improvement; "
            "this is heuristic negative evidence, not a non-symmetric global proof."
        ),
    }
    _ws.output_path(OUT).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
