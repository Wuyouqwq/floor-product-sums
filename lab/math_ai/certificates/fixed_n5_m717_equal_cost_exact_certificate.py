#!/usr/bin/env python3
"""Exact same-cost score-717 construction and fixed-graph KKT certificate."""

from __future__ import annotations

from math_ai import workspace as _ws

from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")
from math_ai.certificates.fixed_n4_full_enum_55_100_audit import Surd
from math_ai.certificates.fixed_n5_full_enum_audit import exact_kkt
from math_ai.theory.fixed_n5_report_io import write_json_report

EDGES = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))


def main() -> None:
    D = 71
    q = (74, 71, 71, 71, 70)
    products = [Fraction(q[i] * q[j], D) for i, j in EDGES]
    weights = tuple(value.numerator // value.denominator for value in products)
    score = sum(weights)
    x = tuple(Surd.sqrt_fraction(Fraction(D)).scale(Fraction(value, D)) for value in q)
    kkt = exact_kkt(weights, tuple(range(5)), x)
    assert score == 717 and sum(q) == 357
    output = {
        "M": 717,
        "vector": "(74,71,71,71,70)/sqrt(71)",
        "edge_order": [list(edge) for edge in EDGES],
        "floor_weights": list(weights),
        "actual_floor_score": score,
        "cost": "357/sqrt(71)",
        "cost_square": "127449/71",
        "same_cost_as_score_718_vector": "(71,71,71,71,73)/sqrt(71)",
        "fixed_graph_exact_KKT": kkt,
        "status": (
            "unconditional same-cost feasible construction and exact fixed-graph optimum; "
            "not a proof that 717 is an actual step or that this is globally optimal"
        ),
    }
    out = HERE / "fixed_n5_m717_equal_cost_exact_certificate.json"
    write_json_report(out, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
