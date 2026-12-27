#!/usr/bin/env python3
"""Exact certificate that M=4047 is an actual fixed-n=5 step."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    M = 4047
    denominator = 350
    numerators = (369, 369, 369, 387, 388)
    products = []
    for i in range(5):
        for j in range(i + 1, 5):
            value = Fraction(numerators[i] * numerators[j], denominator)
            products.append(
                {
                    "edge": [i, j],
                    "product": f"{value.numerator}/{value.denominator}",
                    "floor": value.numerator // value.denominator,
                }
            )
    score = sum(item["floor"] for item in products)
    numerator_sum = sum(numerators)
    cost_square = Fraction(numerator_sum * numerator_sum, denominator)
    next_lower_square = Fraction(5 * (M + 1), 2)
    strict_gap = next_lower_square - cost_square
    assert score == M
    assert cost_square < next_lower_square
    assert strict_gap == Fraction(38, 175)
    output = {
        "M": M,
        "vector": "(369,369,369,387,388)/sqrt(350)",
        "products_and_floors": products,
        "actual_floor_score": score,
        "cost": "1882/sqrt(350)",
        "cost_square": f"{cost_square.numerator}/{cost_square.denominator}",
        "next_threshold_continuous_lower_square": str(next_lower_square),
        "strict_square_gap": f"{strict_gap.numerator}/{strict_gap.denominator}",
        "logic": "g5(4047)^2 <= 1770962/175 < 10120 <= g5(4048)^2",
        "status": "exact unconditional actual-step certificate",
    }
    out = HERE / "fixed_n5_m4047_step_certificate.json"
    write_json_report(out, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
