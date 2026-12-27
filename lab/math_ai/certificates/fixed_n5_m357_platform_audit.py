from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


def pair(x: Fraction) -> list[int]:
    return [x.numerator, x.denominator]


def main() -> None:
    m = 357
    upper = Fraction(31_329, 35)
    pmax = Fraction(2, 5) * upper
    radius2 = Fraction(8, 5) * (pmax - m)
    lower_mean2 = Fraction(m, 10)
    upper_mean2 = upper / 25
    lower_margin = (lower_mean2 + radius2 - 21) ** 2 - 4 * lower_mean2 * radius2
    upper_margin = (53 - upper_mean2 - radius2) ** 2 - 4 * upper_mean2 * radius2
    assert lower_margin > 0 and upper_margin > 0
    q = (35, 35, 35, 33, 39)
    d = 35
    score = integer_floor_pair_score(q, d)
    assert score == m and Fraction(sum(q) ** 2, d) == upper
    connected = json.loads(_ws.read_text(HERE / "fixed_n5_m357_connected_basic_exact_w22_52.json"))
    disconnected = json.loads(
        _ws.read_text(HERE / "fixed_n5_m357_disconnected_basic_exact_w22_52.json")
    )
    assert connected["best_cost_square"] == "31329/35"
    assert not connected["below_upper"]
    assert disconnected["k3_plus_k2_below_upper"] == 0
    assert disconnected["p3_plus_k2_below_upper"] == 0
    result = {
        "M": m,
        "candidate_upper_square": pair(upper),
        "same_cost_exact_predecessor": {"numerators": list(q), "D": d, "actual_score": score},
        "pair_sum_upper": pair(pmax),
        "coordinate_deviation_radius_square_upper": pair(radius2),
        "active_integer_product_range": [22, 52],
        "lower_endpoint_square_margin_over_21": pair(lower_margin),
        "upper_endpoint_square_margin_below_53": pair(upper_margin),
        "connected_exact_enumeration": connected,
        "disconnected_exact_enumeration": disconnected,
        "conclusion": "g_5(357)^2=g_5(358)^2=31329/35; M357 is an exact-score platform predecessor, not an actual step",
    }
    write_json_report(HERE.joinpath("fixed_n5_m357_platform_audit.json"), result)
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "active_integer_product_range",
                    "same_cost_exact_predecessor",
                    "conclusion",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
