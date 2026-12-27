from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


def pair(x: Fraction) -> list[int]:
    return [x.numerator, x.denominator]


def main() -> None:
    witness_u = Fraction(10_349_089, 11_248)
    w = 368
    pmax = Fraction(2, 5) * witness_u
    variance_radius2 = Fraction(8, 5) * (pmax - w)
    # If T^2<=U and floor score>=368, coordinate deviations from T/5
    # have square at most variance_radius2.
    lower_mean2 = Fraction(w, 10)
    upper_mean2 = witness_u / 25
    lower_lhs = lower_mean2 + variance_radius2 - 34
    lower_square_margin = lower_lhs**2 - 4 * lower_mean2 * variance_radius2
    upper_lhs = 40 - upper_mean2 - variance_radius2
    upper_square_margin = upper_lhs**2 - 4 * upper_mean2 * variance_radius2
    assert lower_lhs > 0 and lower_square_margin > 0
    assert upper_lhs > 0 and upper_square_margin > 0

    connected = json.loads(_ws.read_text(HERE / "fixed_n5_m368_connected_basic_exact_w35_39.json"))
    disconnected = json.loads(
        _ws.read_text(HERE / "fixed_n5_m368_disconnected_basic_exact_w35_39.json")
    )
    assert connected["counts"] == [625, 625, 625, 3125, 3125, 3125, 3125]
    assert connected["best_cost_square"] == "8281/9"
    assert not connected["below_upper"]
    assert disconnected["k3_plus_k2_below_upper"] == 0
    assert disconnected["k3_plus_k2_equal_upper"] == 0
    assert disconnected["p3_plus_k2_below_upper"] == 0
    assert disconnected["p3_plus_k2_equal_upper"] == 0
    candidate368 = Fraction(8281, 9)
    assert candidate368 > witness_u
    result = {
        "target_right_neighbor": 368,
        "left_M367_witness_cost_square": pair(witness_u),
        "pair_sum_upper": pair(pmax),
        "coordinate_deviation_radius_square_upper": pair(variance_radius2),
        "active_integer_product_range": [35, 39],
        "lower_endpoint_exact_square_margin_over_34": pair(lower_square_margin),
        "upper_endpoint_exact_square_margin_below_40": pair(upper_square_margin),
        "basic_support_atlas": "../results/FIXED_N5_BASIC_KKT_TOPOLOGY_ATLAS.md (9 classes)",
        "connected_classes_exact_enumeration": connected,
        "disconnected_classes_exact_enumeration": disconnected,
        "best_score368_basic_cost_square": pair(candidate368),
        "strict_gap_above_M367_witness": pair(candidate368 - witness_u),
        "conclusion": "every score>=368 vector costs strictly more than the M367 witness; hence M367 is actual",
        "dependency_note": "KKT plus conic Caratheodory reduces any fixed-demand optimum to one of the nine no-isolate basic supports; support<=4 is excluded by the n=4 balanced-cut lower bound",
    }
    write_json_report(HERE.joinpath("fixed_n5_m368_basic_stability_audit.json"), result)
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "active_integer_product_range",
                    "best_score368_basic_cost_square",
                    "strict_gap_above_M367_witness",
                    "conclusion",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
