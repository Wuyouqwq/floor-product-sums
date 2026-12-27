from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")

CASES = [
    # M, q, D, right active-weight range
    (347, (216, 210, 252, 217, 252), 1512, 32, 38),
    (337, (287, 238, 287, 245, 246), 2009, 31, 36),
    (327, (680, 561, 680, 578, 580), 11560, 31, 35),
    (317, (429, 352, 429, 363, 364), 4719, 30, 34),
    (307, (210, 180, 210, 210, 175), 1260, 30, 32),
]


def pair(x: Fraction) -> list[int]:
    return [x.numerator, x.denominator]


def main() -> None:
    rows = []
    for m, q, d, lo, hi in CASES:
        score = integer_floor_pair_score(q, d)
        assert score == m
        u = Fraction(sum(q) ** 2, d)
        right = m + 1
        pmax = Fraction(2, 5) * u
        radius2 = Fraction(8, 5) * (pmax - right)
        assert radius2 >= 0
        lower_mean2 = Fraction(right, 10)
        upper_mean2 = u / 25
        lower_margin = (lower_mean2 + radius2 - (lo - 1)) ** 2 - 4 * lower_mean2 * radius2
        upper_margin = ((hi + 1) - upper_mean2 - radius2) ** 2 - 4 * upper_mean2 * radius2
        assert lower_margin > 0 and upper_margin > 0
        connected = json.loads(
            _ws.read_text(HERE / f"fixed_n5_m{right}_stability_connected_exact.json")
        )
        disconnected = json.loads(
            _ws.read_text(HERE / f"fixed_n5_m{right}_stability_disconnected_exact.json")
        )
        best_right = Fraction(*map(int, connected["best_cost_square"].split("/")))
        assert best_right > u and not connected["below_upper"]
        assert disconnected["k3_plus_k2_below_upper"] == 0
        assert disconnected["k3_plus_k2_equal_upper"] == 0
        assert disconnected["p3_plus_k2_below_upper"] == 0
        assert disconnected["p3_plus_k2_equal_upper"] == 0
        rows.append(
            {
                "M": m,
                "witness_numerators": list(q),
                "D": d,
                "actual_score": score,
                "witness_cost_square": pair(u),
                "right_target": right,
                "right_active_integer_product_range": [lo, hi],
                "lower_endpoint_square_margin": pair(lower_margin),
                "upper_endpoint_square_margin": pair(upper_margin),
                "right_exact_basic_minimum_square": pair(best_right),
                "strict_right_minus_witness_gap": pair(best_right - u),
                "conclusion": f"M={m} is an actual step",
            }
        )
    result = {
        "rows": rows,
        "all_actual_steps": [r["M"] for r in rows],
        "sharp_contiguous_all_step_threshold": 358,
        "highest_platform": 357,
        "global_classification_status": "complete; no open odd M remain",
        "proof_dependency": "nine-class basic KKT support atlas; exact rational/quadratic-surd enumeration; n<=4 balanced-cut exclusion",
    }
    write_json_report(HERE.joinpath("fixed_n5_decade_block_steps_audit.json"), result)
    print(
        json.dumps(
            {
                "all_actual_steps": result["all_actual_steps"],
                "sharp_contiguous_all_step_threshold": 358,
                "highest_platform": 357,
                "global_classification_status": result["global_classification_status"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
