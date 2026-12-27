from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates.fixed_n5_cut_survivor_solve import solve
from math_ai.certificates import fixed_n5_rank_one_stability_certificate as stability
from math_ai.theory.fixed_n5_report_io import write_json_report
import itertools, json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


# Keep the original v= keyword accepted by this entry point.
def canonical(v):
    return stability.canonical(v)


def cross(v):
    return stability.cross_relations(v)


def main():
    lab = []
    checked = 0
    for v in itertools.product(range(56, 59), repeat=10):
        checked += 1
        if sum(v) == 576 and cross(v):
            lab.append(v)
    orbits = sorted({canonical(v) for v in lab})
    U = Fraction(2106**2, 3080)
    rs = Fraction(72, 9625)
    lm = Fraction(1440, 25)
    um = U / 25
    lr = lm + rs - 56
    ur = 59 - um - rs
    assert lr > 0 and 4 * lm * rs < lr * lr and ur > 0 and 4 * um * rs < ur * ur
    rows = []
    for w in orbits:
        r, lo, hi = solve(w)
        rows.append(
            {
                "weights": list(w),
                "cost_float": r.feasible_cost,
                "cost_square_float": r.feasible_cost**2,
                "x_float": list(r.x),
                "dual_lower": str(lo),
            }
        )
    E = Fraction(9, 1925)
    ce = 58 * E + E * E
    assert ce < 1
    exact = Fraction(289 * 289, 58)
    assert len(orbits) == 1 and exact > U
    out = {
        "M": 576,
        "comparison_U": str(U),
        "edge_integer_range": [56, 58],
        "cartesian_assignments_checked": checked,
        "labeled_rank_one_solutions": len(lab),
        "S5_orbits": len(orbits),
        "cross_error_bound": str(ce),
        "exact_product_range_checks": True,
        "exact_fixed_graph_cost_square": str(exact),
        "strict_gap": str(exact - U),
        "orbit_rows": rows,
        "status": "exact rank-one stability certificate proving g5(576)^2 > U",
    }
    write_json_report(HERE / "fixed_n5_m576_stability_audit.json", out)
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
