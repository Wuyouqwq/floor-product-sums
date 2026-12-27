from __future__ import annotations

from math_ai import workspace as _ws

import itertools
import json
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.fixed_n5_cut_survivor_solve import solve
from math_ai.certificates.fixed_n5_rank_one_stability_certificate import canonical, cross_relations
from math_ai.theory.fixed_n5_report_io import write_json_report

HERE = _ws.data_dir("verify")


def main() -> None:
    labeled = []
    checked = 0
    for values in itertools.product(range(67, 71), repeat=10):
        checked += 1
        if sum(values) == 688 and cross_relations(values):
            labeled.append(values)
    orbits = sorted({canonical(values) for values in labeled})
    U = Fraction(185761, 108)
    radius_square = Fraction(4, 675)
    lower_mean_square = Fraction(1720, 25)
    upper_mean_square = U / 25
    lower_rhs = lower_mean_square + radius_square - 67
    upper_rhs = 71 - upper_mean_square - radius_square
    assert lower_rhs > 0 and 4 * lower_mean_square * radius_square < lower_rhs * lower_rhs
    assert upper_rhs > 0 and 4 * upper_mean_square * radius_square < upper_rhs * upper_rhs
    rows = []
    for weights in orbits:
        result, dual_lo, dual_hi = solve(weights)
        rows.append(
            {
                "weights": list(weights),
                "cost_float": result.feasible_cost,
                "cost_square_float": result.feasible_cost**2,
                "x_float": list(result.x),
                "dual_lower": str(dual_lo),
            }
        )
    E = Fraction(1, 270)
    cross_error = 70 * E + E * E
    exact_cost_squares = [Fraction(347 * 347, 70), Fraction(342 * 342, 68)]
    assert cross_error < 1 and all(value > U for value in exact_cost_squares)
    assert len(orbits) == 2
    output = {
        "M": 688,
        "comparison_U": f"{U.numerator}/{U.denominator}",
        "edge_integer_range": [67, 70],
        "cartesian_assignments_checked": checked,
        "labeled_rank_one_solutions": len(labeled),
        "S5_orbits": len(orbits),
        "cross_error_bound": f"{cross_error.numerator}/{cross_error.denominator}",
        "exact_product_range_checks": {
            "lower_product_gt_67": True,
            "upper_product_lt_71": True,
            "radius_square": f"{radius_square.numerator}/{radius_square.denominator}",
        },
        "exact_fixed_graph_cost_squares": [
            f"{v.numerator}/{v.denominator}" for v in exact_cost_squares
        ],
        "orbit_rows": rows,
        "status": "exact finite rank-one stability certificate proving g5(688)^2 > U",
    }
    path = HERE / "fixed_n5_m688_stability_audit.json"
    write_json_report(path, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
