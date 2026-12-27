from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    m = 239
    upper = Fraction(600)
    q = (24, 24, 24, 23, 25)
    d = 24
    score = integer_floor_pair_score(q, d)
    assert score == m and Fraction(sum(q) ** 2, d) == upper
    pmax = Fraction(2, 5) * upper
    radius2 = Fraction(8, 5) * (pmax - m)
    lower_mean2 = Fraction(m, 10)
    upper_mean2 = upper / 25
    lower_margin = (lower_mean2 + radius2 - 13) ** 2 - 4 * lower_mean2 * radius2
    upper_margin = (38 - upper_mean2 - radius2) ** 2 - 4 * upper_mean2 * radius2
    assert lower_margin == Fraction(329, 100)
    assert upper_margin == Fraction(4, 25)
    connected = json.loads(_ws.read_text(HERE / "fixed_n5_m239_connected_basic_exact_w14_37.json"))
    disconnected = json.loads(
        _ws.read_text(HERE / "fixed_n5_m239_disconnected_basic_exact_w14_37.json")
    )
    assert connected["best_cost_square"] == "600/1" and not connected["below_upper"]
    assert disconnected["k3_plus_k2_below_upper"] == 0
    assert disconnected["p3_plus_k2_below_upper"] == 0
    result = {
        "M": m,
        "same_cost_exact_vector": {
            "numerators": list(q),
            "D": d,
            "score": score,
            "cost_square": [600, 1],
        },
        "active_integer_product_range": [14, 37],
        "endpoint_square_margins": {"lower_over_13": [329, 100], "upper_below_38": [4, 25]},
        "connected_exact_enumeration": connected,
        "disconnected_exact_enumeration": disconnected,
        "conclusion": "g_5(239)^2=g_5(240)^2=600; 239 is not actual",
        "eventual_threshold_note": "M239 is a platform, but M357 is the highest platform; the exact eventual all-step threshold is 358",
    }
    write_json_report(HERE.joinpath("fixed_n5_m239_platform_audit.json"), result)
    print(
        json.dumps(
            {
                "conclusion": result["conclusion"],
                "eventual_threshold_note": result["eventual_threshold_note"],
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
