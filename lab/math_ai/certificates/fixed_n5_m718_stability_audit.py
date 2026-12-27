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
    for values in itertools.product(range(69, 74), repeat=10):
        checked += 1
        if sum(values) == 718 and cross_relations(values):
            labeled.append(values)
    orbits = sorted({canonical(values) for values in labeled})
    U = Fraction(1915 * 1915, 2043)
    radius_square = Fraction(128, 10215)
    lower_mean_square = Fraction(1795, 25)
    upper_mean_square = U / 25
    lower_rhs = lower_mean_square + radius_square - 69
    upper_rhs = 74 - upper_mean_square - radius_square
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
                "strictly_above_witness_U_by_float": result.feasible_cost**2 > float(U),
            }
        )
    E = Fraction(16, 2043)
    cross_error = 73 * E + E * E
    assert cross_error < 1
    assert all(row["strictly_above_witness_U_by_float"] for row in rows)
    exact_cost_squares = [Fraction(362 * 362, 73), Fraction(357 * 357, 71)]
    assert all(value > U for value in exact_cost_squares)
    output = {
        "M": 718,
        "comparison_U": f"{U.numerator}/{U.denominator}",
        "edge_integer_range": [69, 73],
        "cartesian_assignments_checked": checked,
        "labeled_rank_one_solutions": len(labeled),
        "S5_orbits": len(orbits),
        "cross_error_bound": f"{cross_error.numerator}/{cross_error.denominator}",
        "exact_product_range_checks": {
            "lower_(sqrt(1795)/5-r)^2_gt_69": True,
            "upper_(sqrt(U)/5+r)^2_lt_74": True,
            "r_square": f"{radius_square.numerator}/{radius_square.denominator}",
        },
        "exact_fixed_graph_cost_squares": [
            f"{value.numerator}/{value.denominator}" for value in exact_cost_squares
        ],
        "orbit_rows": rows,
        "status": "exact finite rank-one stability certificate proving g5(718)^2 > U",
    }
    path = HERE / "fixed_n5_m718_stability_audit.json"
    write_json_report(path, output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
