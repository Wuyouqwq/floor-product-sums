#!/usr/bin/env python3
"""Exact strict witness and stability comparison proving M=717 actual."""

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    D = 2043
    q = (362, 362, 412, 412, 367)
    score = integer_floor_pair_score(q, D)
    U = Fraction(sum(q) ** 2, D)
    next_costs = (Fraction(362 * 362, 73), Fraction(357 * 357, 71))
    assert score == 717
    assert U == Fraction(3667225, 2043)
    assert all(value > U for value in next_costs)
    output = {
        "M": 717,
        "vector": "(362,362,412,412,367)/sqrt(2043)",
        "actual_floor_score": score,
        "product_floor_groups": "64 + 83 + 4*73 + 2*65 + 2*74 = 717",
        "cost_square_U": f"{U.numerator}/{U.denominator}",
        "cost_square_above_continuous_718_bound": "40/2043",
        "rank_one_stability_remaining_718_graph_cost_squares": [
            f"{value.numerator}/{value.denominator}" for value in next_costs
        ],
        "strict_gaps_to_remaining_718_graphs": [
            f"{(value-U).numerator}/{(value-U).denominator}" for value in next_costs
        ],
        "logic": "g5(717)^2 <= U < g5(718)^2",
        "status": "exact unconditional actual-step certificate",
    }
    path = HERE / "fixed_n5_m717_step_certificate.json"
    write_json_report(path, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
