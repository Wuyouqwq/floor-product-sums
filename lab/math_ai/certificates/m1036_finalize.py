#!/usr/bin/env python3
"""Convert the independent C++ M=1036 audit to the low-cost checkpoint schema."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.kkt_audit import audit_vector
from math_ai.certificates.scan_scaled_grids import canonical_json
from math_ai.certificates.verify_frontier import floor_score, vector_key


def main() -> None:
    here = Path("research/verify")
    raw = json.loads(_ws.read_text(here / "m1036_cpp_result.json", encoding="utf-8"))
    csv_path = here.parent / "frontier" / "merged_m10000" / "final_v2" / "final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        row = next(r for r in csv.DictReader(handle) if int(r["candidate_score"]) == 1036)
    q = tuple(int(v) for v in raw["exact_partitions"][0])
    d = int(raw["d"])
    L = int(raw["L"])
    M = 1036
    assert len(raw["exact_partitions"]) == 1
    assert raw["maximum_score"] == M and not raw["overrun"]
    assert sum(q) == L and floor_score(q, d) == M
    kkt = audit_vector(M, q, d, "m10000_lowcost_cpp_independent")
    assert kkt["exact_rational_kkt_certificate"]
    cost_sq = Fraction(L * L, d)
    record = {
        "version": 1,
        "signature": row["construction_json"],
        "scaled_total_limit": 64,
        "score": M,
        "range_start": int(row["range_start"]),
        "cost_decimal": row["cost_decimal"],
        "cost_expression": row["cost_expression"],
        "cost_key": {
            "squared_numerator": cost_sq.numerator,
            "squared_denominator": cost_sq.denominator,
        },
        "base_denominator": d,
        "base_total": L,
        "grids": [
            {
                "scale": 1,
                "L": L,
                "d": d,
                "maximum_score": M,
                "exact_count": 1,
                "overrun_count": 0,
                "visited_relevant_leaves": raw["visited_relevant_leaves"],
                "pruned_branches": raw["pruned_branches"],
            }
        ],
        "multiplicity_lower_bound": 1,
        "canonical_constructions": [
            {
                "canonical": canonical_json(vector_key(q, d)),
                "source": {"q": list(q), "d": d, "L": L, "scale": 1},
            }
        ],
        "same_cost_max_score": M,
        "overrun": False,
        "all_fixed_graph_kkt": True,
        "kkt_records": [kkt],
        "runtime_seconds": raw["runtime_seconds"],
        "evidence_scope": raw["scope"]
        + "; L>64 means no finer equivalent scale lies within the configured total-numerator limit",
    }
    output = here / "frontier10000_lowcost_parts" / "M1036.json"
    _ws.output_path(output).write_text(
        json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps({"checkpoint": str(output), "score": M, "exact": 1, "overrun": False}))


if __name__ == "__main__":
    main()
